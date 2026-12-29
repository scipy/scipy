/*
This file is part of the ducc FFT library.

Copyright (C) 2010-2026 Max-Planck-Society
Copyright (C) 2019 Peter Bell
Copyright (C) 2026 Philipp Arras

Authors: Martin Reinecke, Philipp Arras, Peter Bell
*/

/* SPDX-License-Identifier: BSD-3-Clause OR GPL-2.0-or-later */

/*
All rights reserved.

Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.
* Redistributions in binary form must reproduce the above copyright notice, this
  list of conditions and the following disclaimer in the documentation and/or
  other materials provided with the distribution.
* Neither the name of the copyright holder nor the names of its contributors may
  be used to endorse or promote products derived from this software without
  specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

/*
 *  This code is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This code is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this code; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
 */

#ifndef DUCC0_FFTND_IMPL_H
#define DUCC0_FFTND_IMPL_H

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <string>
#include <stdexcept>
#include <memory>
#include <tuple>
#include <vector>
#include <complex>
#include <algorithm>
#include <mutex>
#include "ducc0/infra/useful_macros.h"
#include "ducc0/infra/error_handling.h"
#include "ducc0/infra/threading.h"
#include "ducc0/infra/system.h"
#include "ducc0/infra/misc_utils.h"
#include "ducc0/infra/simd.h"
#include "ducc0/infra/mav.h"
#include "ducc0/infra/aligned_array.h"
#include "ducc0/math/cmplx.h"
#include "ducc0/math/unity_roots.h"
#include "ducc0/fft/fft1d_impl.h"

/** \file fftnd_impl.h
 *  Implementation of multi-dimensional Fast Fourier and related transforms
 *  \copyright Copyright (C) 2010-2021 Max-Planck-Society
 *  \copyright Copyright (C) 2019 Peter Bell
 *  \copyright
 *  \copyright For the odd-sized DCT-IV transforms:
 *  \copyright   Copyright (C) 2003, 2007-14 Matteo Frigo
 *  \copyright   Copyright (C) 2003, 2007-14 Massachusetts Institute of Technology
 *
 * \authors Martin Reinecke, Peter Bell
 */

namespace DUCC0_NAMESPACE {

namespace detail_fft {

using namespace std;

namespace {

struct util // hack to avoid duplicate symbols
  {
  static void sanity_check_axes(size_t ndim, const shape_t &axes)
    {
    if (ndim==1)
      {
      if ((axes.size()!=1) || (axes[0]!=0))
        throw invalid_argument("bad axes");
      return;
      }
    shape_t tmp(ndim,0);
    if (axes.empty()) throw invalid_argument("no axes specified");
    for (auto ax : axes)
      {
      if (ax>=ndim) throw invalid_argument("bad axis number");
      if (++tmp[ax]>1) throw invalid_argument("axis specified repeatedly");
      }
    }

  DUCC0_NOINLINE static void sanity_check_onetype(const fmav_info &a1,
    const fmav_info &a2, bool inplace, const shape_t &axes)
    {
    MR_assert(a1.ndim()>0, "arrays must be at least 1D");
    sanity_check_axes(a1.ndim(), axes);
    for (auto ax : axes)
      MR_assert(a1.shape(ax)>0, "no zero-sized FFTs");
    MR_assert(a1.conformable(a2), "array sizes are not conformable");
    if (inplace) MR_assert(a1.stride()==a2.stride(), "stride mismatch");
    }
  DUCC0_NOINLINE static void sanity_check_cr(const fmav_info &ac,
    const fmav_info &ar, bool inplace, const size_t axis)
    {
    MR_assert(ac.ndim()>0, "arrays must be at least 1D");
    if (axis>=ac.ndim()) throw invalid_argument("bad axis number");
    MR_assert(ac.ndim()==ar.ndim(), "dimension mismatch");
    MR_assert(ar.shape(axis)>0, "no zero-sized FFTs");
    for (size_t i=0; i<ac.ndim(); ++i)
      {
      if (i==axis)
        {
        MR_assert(ac.shape(i) == ar.shape(i)/2+1, "axis length mismatch");
        if (inplace)
          {
          MR_assert((ac.shape(i)==1) || (ac.stride(i)==1),
            "stride on halfcomplex axis must be 1");
          MR_assert((ar.shape(i)==1) || (ar.stride(i)==1),
            "stride on halfcomplex axis must be 1");
          }
        }
      else
        {
        MR_assert(ac.shape(i) == ar.shape(i), "axis length mismatch");
        if (inplace)
          MR_assert((ac.shape(i)==1) || (2*ac.stride(i)==ar.stride(i)),
            "stride mismatch");
        }
      }
    }
  DUCC0_NOINLINE static void sanity_check_cr(const fmav_info &ac,
    const fmav_info &ar, bool inplace, const shape_t &axes)
    {
    sanity_check_axes(ac.ndim(), axes);
    sanity_check_cr(ac, ar, inplace, axes.back());
    for (auto ax : axes)
      MR_assert(ar.shape(ax)>0, "no zero-sized FFTs");
    }

  // the threads a single transform gets (nthreads==1 skips the lookup of
  // the thread pool)
  static size_t nthreads_1d(size_t nthreads)
    { return (nthreads==1) ? 1 : adjust_nthreads(nthreads); }

  /* A pass over data of the given size in cache costs about 0.1 ns per byte
     on one thread (any dtype and kind). */
  static double pass_time_ns(size_t bytes) { return 0.1*double(bytes); }
  /* Of 1..tmax threads, the number t that minimises work/t plus the pool's
     cost of a parallel region on t threads (convex in t). */
  static size_t best_threads(double work_ns, size_t tmax)
    {
    size_t t=1;
    for (double cur=work_ns; t<tmax; ++t)
      {
      double next = work_ns/double(t+1)+parallel_region_cost_ns(t+1);
      if (next>=cur) break;
      cur = next;
      }
    return t;
    }
  /* Threads for the transforms along axis: at most one per vlen lines. Each
     line adds about 7 ns of walking (copies, plan call; lines of 4: half the
     time). */
  static size_t thread_count (size_t nthreads, const fmav_info &info,
    size_t axis, size_t vlen, size_t elbytes)
    {
    if (nthreads==1) return 1;
    size_t nlines = info.size()/info.shape(axis);
    size_t tmax = std::min(nlines/vlen, adjust_nthreads(nthreads));
    return best_threads(pass_time_ns(info.size()*elbytes)+7.*double(nlines), tmax);
    }

  /* DUCC0_FFT_TRACE set and not "0": the drivers print what they decide
     (plans, four-step splits, how lines are walked) to stderr, one line per
     decision; drivers nested in a plan (four-step) print, too. */
  static bool trace()
    {
    static const bool on = []{ auto e=getenv("DUCC0_FFT_TRACE"); return e && (string(e)!="0"); }();
    return on;
    }
  static void trace_line(const string &msg)
    { cerr << (prefix_lines(msg, "ducc0.fft: ")+"\n"); }
  // "axis 1 of (8,4096) str (4096,1)->(1,8)"
  static string axis_info(const fmav_info &in, const fmav_info &out, size_t axis)
    {
    auto tup = [](const auto &v)
      {
      string res="(";
      for (size_t i=0; i<v.size(); ++i) res += (i ? "," : "")+to_string(v[i]);
      return res+")";
      };
    return "axis "+to_string(axis)+" of "+tup(in.shape())+" str "+tup(in.stride())
      +"->"+tup(out.stride());
    }
  };

//
// multi-D infrastructure
//

template<typename T> shared_ptr<T> get_plan(size_t length, bool vectorize=false,
  size_t nthreads=1)
  {
#ifdef DUCC0_NO_FFT_CACHE
  return make_shared<T>(length, vectorize, nthreads);
#else
  constexpr size_t nmax=10;
  struct entry { size_t n; bool vectorize; size_t nthreads; shared_ptr<T> ptr; };
  static array<entry, nmax> cache{{{0,false,1,nullptr}}};
  static array<size_t, nmax> last_access{{0}};
  static size_t access_counter = 0;
  // CAUTION: we have to use "real" mutexes/lock_guards here to safeguard
  // against concurrent calls from the outside world.
  // Ducc's own LockGuard/Mutex classes may be no-ops if the code
  // is compiled with DUCC0_NO_LOWLEVEL_THREADING.
  static std::mutex mut;

  auto find_in_cache = [&]() -> shared_ptr<T>
    {
    for (size_t i=0; i<nmax; ++i)
      if (cache[i].ptr && (cache[i].n==length) && (cache[i].vectorize==vectorize)
          && (cache[i].nthreads==nthreads))
        {
        // no need to update if this is already the most recent entry
        if (last_access[i]!=access_counter)
          {
          last_access[i] = ++access_counter;
          // Guard against overflow
          if (access_counter == 0)
            last_access.fill(0);
          }
        return cache[i].ptr;
        }

    return nullptr;
    };

  {
  std::lock_guard<std::mutex> lock(mut);

  auto p = find_in_cache();
  if (p) return p;
  }
  auto plan = make_shared<T>(length, vectorize, nthreads);
  // building a plan costs up to half a transform at every length (SIMD
  // driver), so cache plans up to a total size
  constexpr size_t budget = size_t(1)<<28;
  if (plan->footprint() > budget)
    return plan;
  {
  std::lock_guard<std::mutex> lock(mut);

  auto p = find_in_cache();
  if (p) return p;

  // evict least recently used plans until the new one fits
  size_t total = plan->footprint(), nused = 0;
  for (const auto &e: cache)
    if (e.ptr) { total += e.ptr->footprint(); ++nused; }
  while ((total>budget) || (nused==nmax))
    {
    size_t lru = nmax;
    for (size_t i=0; i<nmax; ++i)
      if (cache[i].ptr && ((lru==nmax) || (last_access[i]<last_access[lru])))
        lru = i;
    total -= cache[lru].ptr->footprint(); --nused;
    cache[lru] = {0, false, 1, nullptr};
    }
  size_t slot = 0;
  while (cache[slot].ptr) ++slot;
  cache[slot] = {length, vectorize, nthreads, plan};
  last_access[slot] = ++access_counter;
  }
  return plan;
#endif
  }

/* Whether a stride of bytes is a multiple of align (a power of two). At a
   multiple of 4 KB, all elements of a line fall into the same set of a 32 KB
   L1 (the sets repeat every 4 KB); at a multiple of 1 KB into at most 4. */
inline bool critical_stride(ptrdiff_t bytes, ptrdiff_t align)
  { return (bytes&(align-1))==0; }

/* Lines at a critical stride are gathered in tiles, so that the input is read
   in long contiguous pieces. Returns the tile size in bytes for lines of
   linebytes bytes. With a large L1 (Apple M: 128 KB) half of it, if that still
   holds 16 lines: the gathered lines then stay in L1. Otherwise, an array
   larger than the last-level cache is read from memory: then as many lines as
   possible (the caller's maximum), i.e. the longest pieces. A smaller one: the
   L2 size (per core); with several threads a quarter of that, so that the
   tiles do not push the array out. */
bool large_l1() { return cache_info().l1>=(size_t(128)<<10); }
size_t critstride_tile(size_t linebytes, bool multithreaded, size_t arraybytes)
  {
  const auto &c = cache_info();
  if (large_l1() && (c.l1/2>=16*linebytes)) return c.l1/2;
  if (arraybytes>c.llc) return ~size_t(0);
  return multithreaded ? c.l2/4 : c.l2;
  }

template<size_t N> class multi_iter
  {
  private:
    // the dimensions other than the active one, all in one allocation
    struct dim_t { size_t shp, pos; ptrdiff_t str_i, str_o; };
    vector<dim_t> d;
    size_t cshp_i, cshp_o, rem;
    ptrdiff_t cstr_i, cstr_o, sstr_i, sstr_o, p_ii, p_i[N], p_oi, p_o[N];
    bool uni_i, uni_o;

    void advance_i()
      {
      for (auto &x: d)
        {
        p_ii += x.str_i;
        p_oi += x.str_o;
        if (++x.pos < x.shp)
          return;
        x.pos = 0;
        p_ii -= ptrdiff_t(x.shp)*x.str_i;
        p_oi -= ptrdiff_t(x.shp)*x.str_o;
        }
      }

  public:
    multi_iter(const fmav_info &iarr, const fmav_info &oarr, size_t idim,
      size_t nshares, size_t myshare)
      : rem(iarr.size()/iarr.shape(idim)), sstr_i(0), sstr_o(0), p_ii(0), p_oi(0)
      {
      MR_assert(oarr.ndim()==iarr.ndim(), "dimension mismatch");
      MR_assert(iarr.ndim()>=1, "not enough dimensions");
      MR_assert(idim<iarr.ndim(), "bad active dimension");
      d.reserve(iarr.ndim());
      for (size_t i=0; i<iarr.ndim(); ++i)
        if (i!=idim)
          {
          MR_assert(iarr.shape(i)==oarr.shape(i), "shape mismatch");
          d.push_back({iarr.shape(i), 0, iarr.stride(i), oarr.stride(i)});
          }
      // Sort the extraneous dimensions in order of ascending output stride;
      // this should improve overall cache re-use and avoid clashes between
      // threads as much as possible.
      sort(d.begin(), d.end(), [](const dim_t &a, const dim_t &b) { return a.str_o<b.str_o; });
      cstr_i = iarr.stride(idim);
      cstr_o = oarr.stride(idim);
      cshp_i = iarr.shape(idim);
      cshp_o = oarr.shape(idim);

      // collapse unneeded dimensions
      for (size_t i=1; i<d.size();)
        if ((d[i].str_i == d[i-1].str_i*ptrdiff_t(d[i-1].shp))
         && (d[i].str_o == d[i-1].str_o*ptrdiff_t(d[i-1].shp)))
          {
          d[i-1].shp *= d[i].shp;
          d.erase(d.begin()+ptrdiff_t(i));
          }
        else
          ++i;
      if (!d.empty())
        {
        sstr_i = d[0].str_i;
        sstr_o = d[0].str_o;
        }

      if (nshares==1) return;
      if (nshares==0) throw runtime_error("can't run with zero threads");
      if (myshare>=nshares) throw runtime_error("impossible share requested");
      auto [lo, hi] = calcShare(nshares, myshare, rem);
      size_t todo = hi-lo;

      // this shouldn't normally happen, but make sure we handle it properly
      if (todo==0)
        { rem=0; return; }

      size_t chunk = rem;
      for (size_t i2=0, i=d.size()-1; i2<d.size(); ++i2,--i)
        {
        chunk /= d[i].shp;
        size_t n_advance = lo/chunk;
        d[i].pos += n_advance;
        p_ii += ptrdiff_t(n_advance)*d[i].str_i;
        p_oi += ptrdiff_t(n_advance)*d[i].str_o;
        lo -= n_advance*chunk;
        }
      MR_assert(lo==0, "must not happen");
      rem = todo;
      }
    void advance(size_t n)
      {
      if (rem<n) throw runtime_error("underrun");
      for (size_t i=0; i<n; ++i)
        {
        p_i[i] = p_ii;
        p_o[i] = p_oi;
        advance_i();
        }
      uni_i = uni_o = true;
      for (size_t i=1; i<n; ++i)
        {
        uni_i = uni_i && (p_i[i]-p_i[i-1] == sstr_i);
        uni_o = uni_o && (p_o[i]-p_o[i-1] == sstr_o);
        }
      rem -= n;
      }
    ptrdiff_t iofs(size_t i) const { return p_i[0] + ptrdiff_t(i)*cstr_i; }
    ptrdiff_t iofs(size_t j, size_t i) const { return p_i[j] + ptrdiff_t(i)*cstr_i; }
    ptrdiff_t iofs_uni(size_t j, size_t i) const { return p_i[0] + ptrdiff_t(j)*sstr_i + ptrdiff_t(i)*cstr_i; }
    ptrdiff_t oofs(size_t i) const { return p_o[0] + ptrdiff_t(i)*cstr_o; }
    ptrdiff_t oofs(size_t j, size_t i) const { return p_o[j] + ptrdiff_t(i)*cstr_o; }
    ptrdiff_t oofs_uni(size_t j, size_t i) const { return p_o[0] + ptrdiff_t(j)*sstr_o + ptrdiff_t(i)*cstr_o; }
    bool uniform_i() const { return uni_i; }
    ptrdiff_t unistride_i() const { return sstr_i; }
    bool uniform_o() const { return uni_o; }
    ptrdiff_t unistride_o() const { return sstr_o; }
    size_t length_in() const { return cshp_i; }
    size_t length_out() const { return cshp_o; }
    ptrdiff_t stride_in() const { return cstr_i; }
    ptrdiff_t stride_out() const { return cstr_o; }
    size_t remaining() const { return rem; }
  };

template<typename T, typename T0> class TmpStorage
  {
  private:
    aligned_array<T> d;
    size_t dofs, dstride;

  public:
    TmpStorage(size_t n_trafo, size_t bufsize_data, size_t bufsize_trafo,
               size_t n_simultaneous, bool inplace)
      {
      if (inplace)  // no data buffer
        {
        d.realloc(bufsize_trafo);
        dofs = dstride = 0;
        return;
        }
      constexpr auto vlen = fft1d_max_simdlen<T0>;
      size_t buffct = std::min(vlen, n_trafo);
      size_t datafct = std::min(vlen, n_trafo);
      if (n_trafo>=n_simultaneous*vlen) datafct = n_simultaneous*vlen;
      dstride = bufsize_data;
      dofs = bufsize_trafo;
      // critical stride avoidance
      if ((dstride!=0)&&((dstride&256)==0)) dstride+=16;
      if ((dofs!=0)&&((dofs&256)==0)) dofs += 16;
      d.realloc(buffct*dofs + datafct*dstride);
      }

    template<typename T2> T2 *transformBuf()
      { return reinterpret_cast<T2 *>(d.data()); }
    template<typename T2> T2 *dataBuf()
      { return reinterpret_cast<T2 *>(d.data()) + dofs; }
    size_t data_stride() const
      { return dstride; }
  };

template<typename T2, typename T, typename T0> class TmpStorage2
  {
  private:
    TmpStorage<T, T0> &stg;

  public:
    using datatype = T2;
    TmpStorage2(TmpStorage<T,T0> &stg_): stg(stg_) {}

    T2 *transformBuf() { return stg.template transformBuf<T2>(); }
    T2 *dataBuf() { return stg.template dataBuf<T2>(); }
    size_t data_stride() const { return stg.data_stride(); }
  };

/* nvec, the number of groups of lines, is a size_t, or one_t for a single
   group: then it is known at compile time, and the functions taking it get
   their own instantiation for that case (without relying on the compiler to
   specialise them). */
using one_t = integral_constant<size_t,1>;

/* Gather nvec groups of vlen lines of the input into SIMD buffers (group g at
   dst+g*vstr, lane l of element i = element i of line g*vlen+l) and scatter
   back. Three cases: lines adjacent in memory (plain vector loads/stores),
   contiguous lines (vlen x vlen register transposes), general strides
   (lane by lane). */
template <DUCC0_SIMDLIKE Tsimd, typename Titer, typename Tn> DUCC0_NOINLINE void copy_input(const Titer &it,
  const cfmav<Cmplx<typename Tsimd::value_type>> &src, Cmplx<Tsimd> * DUCC0_RESTRICT dst, Tn nvec, size_t vstr)
  {
  constexpr auto vlen=Tsimd::size();
  const Cmplx<typename Tsimd::value_type> * DUCC0_RESTRICT ptr = src.data();
  const size_t len = it.length_in();
  if (it.uniform_i() && (it.unistride_i()==1))
    {
    for (size_t i=0; i<len; ++i)
      for (size_t j0=0; j0<nvec; ++j0)
        dst[j0*vstr+i] = vload<Tsimd>(ptr+it.iofs_uni(j0*vlen,i));
    return;
    }
  size_t i=0;
  if (it.stride_in()==1)
    for (; i+vlen<=len; i+=vlen)
      for (size_t j0=0; j0<nvec; ++j0)
        {
        array<Cmplx<Tsimd>,vlen> v;
        for (size_t j1=0; j1<vlen; ++j1) v[j1] = vload<Tsimd>(ptr+it.iofs(j0*vlen+j1,i));
        transpose(v);
        for (size_t k=0; k<vlen; ++k) dst[j0*vstr+i+k] = v[k];
        }
  for (; i<len; ++i)
    for (size_t j0=0; j0<nvec; ++j0)
      for (size_t j1=0; j1<vlen; ++j1)
        {
        dst[j0*vstr+i].r[j1] = ptr[it.iofs(j0*vlen+j1,i)].r;
        dst[j0*vstr+i].i[j1] = ptr[it.iofs(j0*vlen+j1,i)].i;
        }
  }
template <DUCC0_SIMDLIKE Tsimd, typename Titer, typename Tn> DUCC0_NOINLINE void copy_input(const Titer &it,
  const cfmav<typename Tsimd::value_type> &src, Tsimd * DUCC0_RESTRICT dst, Tn nvec, size_t vstr)
  {
  constexpr auto vlen=Tsimd::size();
  const typename Tsimd::value_type * DUCC0_RESTRICT ptr = src.data();
  const size_t len = it.length_in();
  if (it.uniform_i() && (it.unistride_i()==1))
    {
    for (size_t i=0; i<len; ++i)
      for (size_t j0=0; j0<nvec; ++j0)
        dst[j0*vstr+i] = loadu<Tsimd>(ptr+it.iofs_uni(j0*vlen,i));
    return;
    }
  size_t i=0;
  if (it.stride_in()==1)
    for (; i+vlen<=len; i+=vlen)
      for (size_t j0=0; j0<nvec; ++j0)
        {
        array<Tsimd,vlen> v;
        for (size_t j1=0; j1<vlen; ++j1) v[j1] = loadu<Tsimd>(ptr+it.iofs(j0*vlen+j1,i));
        DUCC0_NAMESPACE::transpose(v);
        for (size_t k=0; k<vlen; ++k) dst[j0*vstr+i+k] = v[k];
        }
  for (; i<len; ++i)
    for (size_t j0=0; j0<nvec; ++j0)
      for (size_t j1=0; j1<vlen; ++j1)
        dst[j0*vstr+i][j1] = ptr[it.iofs(j0*vlen+j1,i)];
  }
template <typename T, typename Titer, typename Tn> DUCC0_NOINLINE void copy_input(const Titer &it,
  const cfmav<T> &src, T * DUCC0_RESTRICT dst, Tn nvec, size_t vstr)
  {
  const T * DUCC0_RESTRICT ptr = src.data();
  if ((nvec==1) && (dst == &src.raw(it.iofs(0)))) return;  // in-place
  const size_t len = it.length_in();
  if (it.stride_in()==1)  // line by line, so that the copies vectorize
    for (size_t j0=0; j0<nvec; ++j0)
      std::copy_n(ptr+it.iofs(j0,0), len, dst+j0*vstr);
  else
    for (size_t i=0; i<len; ++i)
      for (size_t j0=0; j0<nvec; ++j0)
        dst[j0*vstr+i] = ptr[it.iofs(j0,i)];
  }
template <typename Tbuf, typename Titer, typename T> DUCC0_NOINLINE void copy_input(const Titer &it,
  const cfmav<T> &src, Tbuf * DUCC0_RESTRICT dst)
  { copy_input(it, src, dst, one_t(), 0); }

template<DUCC0_SIMDLIKE Tsimd, typename Titer, typename Tn> DUCC0_NOINLINE void copy_output(const Titer &it,
  const Cmplx<Tsimd> * DUCC0_RESTRICT src, const vfmav<Cmplx<typename Tsimd::value_type>> &dst, Tn nvec, size_t vstr)
  {
  constexpr auto vlen=Tsimd::size();
  Cmplx<typename Tsimd::value_type> * DUCC0_RESTRICT ptr = dst.data();
  const size_t len = it.length_out();
  if (it.uniform_o() && (it.unistride_o()==1))
    {
    for (size_t i=0; i<len; ++i)
      for (size_t j0=0; j0<nvec; ++j0)
        vstore(src[j0*vstr+i], ptr+it.oofs_uni(j0*vlen,i));
    return;
    }
  size_t i=0;
  if (it.stride_out()==1)
    for (; i+vlen<=len; i+=vlen)
      for (size_t j0=0; j0<nvec; ++j0)
        {
        array<Cmplx<Tsimd>,vlen> v;
        for (size_t k=0; k<vlen; ++k) v[k] = src[j0*vstr+i+k];
        transpose(v);
        for (size_t j1=0; j1<vlen; ++j1) vstore(v[j1], ptr+it.oofs(j0*vlen+j1,i));
        }
  for (; i<len; ++i)
    for (size_t j0=0; j0<nvec; ++j0)
      for (size_t j1=0; j1<vlen; ++j1)
        ptr[it.oofs(j0*vlen+j1,i)].Set(src[j0*vstr+i].r[j1],src[j0*vstr+i].i[j1]);
  }
template<DUCC0_SIMDLIKE Tsimd, typename Titer, typename Tn> DUCC0_NOINLINE void copy_output(const Titer &it,
  const Tsimd * DUCC0_RESTRICT src, const vfmav<typename Tsimd::value_type> &dst, Tn nvec, size_t vstr)
  {
  constexpr auto vlen=Tsimd::size();
  typename Tsimd::value_type * DUCC0_RESTRICT ptr = dst.data();
  const size_t len = it.length_out();
  if (it.uniform_o() && (it.unistride_o()==1))
    {
    for (size_t i=0; i<len; ++i)
      for (size_t j0=0; j0<nvec; ++j0)
        storeu(src[j0*vstr+i], ptr+it.oofs_uni(j0*vlen,i));
    return;
    }
  size_t i=0;
  if (it.stride_out()==1)
    for (; i+vlen<=len; i+=vlen)
      for (size_t j0=0; j0<nvec; ++j0)
        {
        array<Tsimd,vlen> v;
        for (size_t k=0; k<vlen; ++k) v[k] = src[j0*vstr+i+k];
        DUCC0_NAMESPACE::transpose(v);
        for (size_t j1=0; j1<vlen; ++j1) storeu(v[j1], ptr+it.oofs(j0*vlen+j1,i));
        }
  for (; i<len; ++i)
    for (size_t j0=0; j0<nvec; ++j0)
      for (size_t j1=0; j1<vlen; ++j1)
        ptr[it.oofs(j0*vlen+j1,i)] = src[j0*vstr+i][j1];
  }
template<typename T, typename Titer, typename Tn> DUCC0_NOINLINE void copy_output(const Titer &it,
  const T * DUCC0_RESTRICT src, const vfmav<T> &dst, Tn nvec, size_t vstr)
  {
  T * DUCC0_RESTRICT ptr = dst.data();
  if ((nvec==1) && (src == &dst.raw(it.oofs(0)))) return;  // in-place
  const size_t len = it.length_out();
  if (it.stride_out()==1)  // line by line, so that the copies vectorize
    for (size_t j0=0; j0<nvec; ++j0)
      std::copy_n(src+j0*vstr, len, ptr+it.oofs(j0,0));
  else
    for (size_t i=0; i<len; ++i)
      for (size_t j0=0; j0<nvec; ++j0)
        ptr[it.oofs(j0,i)] = src[j0*vstr+i];
  }
template<typename Tbuf, typename Titer, typename T> DUCC0_NOINLINE void copy_output(const Titer &it,
  const Tbuf * DUCC0_RESTRICT src, const vfmav<T> &dst)
  { copy_output(it, src, dst, one_t(), 0); }

template <typename T, size_t vlen> struct add_vec
  { using type = typename simd_select<T, vlen>::type; };
template <typename T, size_t vlen> struct add_vec<Cmplx<T>, vlen>
  { using type = Cmplx<typename simd_select<T, vlen>::type>; };
template <typename T, size_t vlen> using add_vec_t = typename add_vec<T, vlen>::type;

template<typename Tin, typename Tout> bool critical_stride(const cfmav<Tin> &in,
  const vfmav<Tout> &out, size_t axis, ptrdiff_t align)
  {
  return critical_stride(in.stride(axis)*ptrdiff_t(sizeof(Tin)), align)
      || critical_stride(out.stride(axis)*ptrdiff_t(sizeof(Tout)), align);
  }

/* How many lines (of len elements of elbytes bytes) along axis to gather at
   once: a multiple of the SIMD width n_simul, for lines that fit into L2.
   Lines at a critical stride: as many as fill a tile (at least 16). Critical
   are multiples of 4 KB, and multiples of 1 KB in an array larger than 3/4
   of the last-level cache (with several threads 3/2): Ryzen 7840U, c2c,
   (128,128,65) axis 0 0.64-0.69 of the time (f64), 0.75-0.82 (f32); 128^3
   axis 1 0.70/0.78; (256,64,64) axis 1 0.66 on 1 and 8 threads; but 1.1x
   slower in arrays of up to 8 MB (64^3 f64 axis 1), on 8 threads also at
   16-17 MB. Also bunched so on one thread: lines whose rows lie in different
   pages (>= 4 KB apart) of an array larger than the last-level cache, which
   come from memory in pieces too short for the prefetchers (2000^2 axis 0:
   0.84-0.86; on 8 threads 1.3-1.6x slower); not with a large L1 (Apple M: up
   to 1.3x slower). Other strided lines with 16-byte vectors and a large L1
   (Apple M, with cache lines of 128 bytes): 256 bytes per row, on several
   threads 64; the two lines of a single group would be only 32 bytes, and the
   next groups would read the same cache lines again.
   Larger bunches were slower otherwise (Ryzen 7840U, f64 axis-0 FHT: up to
   1.3x with AVX2, 1.2x with SSE2). */
template<typename T0, typename Tin, typename Tout> size_t lines_per_bunch(const cfmav<Tin> &in,
  const vfmav<Tout> &out, size_t axis, size_t len, size_t elbytes, size_t n_simul,
  bool multithreaded)
  {
  constexpr size_t nmax=64;
  bool same = static_cast<const void *>(in.data())==static_cast<const void *>(out.data());
  size_t arraybytes = sizeof(Tin)*in.size() + (same ? 0 : sizeof(Tout)*out.size());
  const size_t llc = cache_info().llc;
  bool far = max(size_t(abs(in.stride(axis)))*sizeof(Tin), size_t(abs(out.stride(axis)))*sizeof(Tout))>=4096;
  if (critical_stride(in, out, axis, 4096)
   || (critical_stride(in, out, axis, 1024) && (4*arraybytes>(multithreaded ? 6 : 3)*llc))
   || (far && (!multithreaded) && (!large_l1()) && (arraybytes>llc)))
    {
    size_t tile = critstride_tile(elbytes*len, multithreaded, arraybytes);
    return max<size_t>(16, min(nmax, tile/(elbytes*len)))/n_simul*n_simul;
    }
  bool nostride = (in.stride(axis)==1) && (out.stride(axis)==1);
  return (nostride || (sizeof(T0)*fft1d_max_simdlen<T0>>16) || !large_l1()) ? n_simul
    : n_simul*max<size_t>(1, (multithreaded ? 64 : 256)/(elbytes*n_simul));
  }

/* Walks the lines of it width by width, from the widest SIMD width lv<=n_simul
   down to single lines: at each width, bunches of n_bunch lines as long as
   that many are left, then groups of lv lines as long as that many are left;
   the rest goes to the narrower widths.
   group(st, nvec) transforms the nvec (size_t, or one_t for a single group)
   groups of lv lines that it has just advanced over; st works on storage with
   the SIMD type of width lv. */
template<typename T, typename T0, typename Titer, typename Fgroup>
void walk_lines(Titer &it, TmpStorage<T,T0> &storage, size_t n_simul, size_t n_bunch,
  Fgroup &&group)
  {
  auto lines = [&](auto lvc)
    {
    constexpr size_t lv = decltype(lvc)::value;
    if constexpr ((lv==1) || use_simdlen<lv,T0>)
      {
      if ((lv>n_simul) || (it.remaining()<lv)) return;
      using T2 = typename conditional_t<(lv>1), add_vec<T,lv>, type_identity<T>>::type;
      TmpStorage2<T2,T,T0> st(storage);
      if (n_bunch>n_simul)
        while (it.remaining()>=n_bunch)
          { it.advance(n_bunch); group(st, n_bunch/lv); }
      while (it.remaining()>=lv)
        { it.advance(lv); group(st, one_t()); }
      }
    };
#ifndef DUCC0_NO_SIMD
  constexpr auto vlen = fft1d_max_simdlen<T0>;
  lines(integral_constant<size_t,vlen>());
#ifndef DUCC0_COMPACT_FFT
  lines(integral_constant<size_t,vlen/2>());
  lines(integral_constant<size_t,vlen/4>());
#endif
#endif
  lines(integral_constant<size_t,1>());
  }

/* Gathers the nvec groups of lines that it has just advanced over into the
   buffers of st, transforms them with exec, and scatters them back; a single
   group (nvec is one_t) from wherever the plan left the result. inplace: a
   single contiguous line, transformed in the output array. */
template<typename Titer, typename T, typename T2, typename T0, typename Tplan, typename Exec,
  typename Tn> DUCC0_NOINLINE void exec_lines(const Titer &it, const cfmav<T> &in,
  const vfmav<T> &out, TmpStorage2<T2,T,T0> &st, const Tplan &plan, const Exec &exec, T0 fct,
  Tn nvec, bool inplace)
  {
  constexpr bool single = is_same_v<Tn,one_t>;
  if constexpr (single && is_same_v<T2,T>)
    if (inplace)
      {
      T *buf = &out.raw(it.oofs(0));
      if (in.data()!=out.data()) copy_input(it, in, buf, nvec, 0);
      exec(plan, buf, st.transformBuf(), fct, true);
      return;
      }
  T2 *buf = st.dataBuf(), *res = buf;
  size_t dstr = st.data_stride();
  copy_input(it, in, buf, nvec, dstr);
  for (size_t k=0; k<nvec; ++k)
    res = exec(plan, buf+k*dstr, st.transformBuf(), fct, !single);
  copy_output(it, single ? res : buf, out, nvec, dstr);
  }


/* How to walk the lines along axis, each of len elements of elbytes bytes,
   with linebytes of buffer per line and bufbytes for the plan: SIMD over
   n_simul lines, n_bunch of them gathered at once (a multiple of n_simul).
   Contiguous lines: SIMD over only as many as fit into L2 (a line too long
   for L2 alone: one at a time, on the vectorised plan). Strided lines: always
   SIMD over lines, also long ones (one at a time, they were up to 1.8x
   slower, at a critical stride up to 6.5x). rowwise: contiguous lines one at
   a time in any case. */
template<typename T0, typename Tin, typename Tout> pair<size_t,size_t> line_groups(
  const cfmav<Tin> &in, const vfmav<Tout> &out, size_t axis, size_t len,
  size_t elbytes, size_t linebytes, size_t bufbytes, bool rowwise, bool multithreaded)
  {
  bool nostride = (in.stride(axis)==1) && (out.stride(axis)==1);
  if (nostride && rowwise) return {1, 1};
  size_t n_simul = fft1d_max_simdlen<T0>;
  if (nostride)
    while ((n_simul>1) && (n_simul*linebytes+bufbytes>cache_info().l2)) n_simul /= 2;
  return {n_simul, lines_per_bunch<T0>(in, out, axis, len, elbytes, n_simul, multithreaded)};
  }

/* The transforms along axis of in, written to out: SIMD groups of lines on
   plan, single lines on vplan. A 1-D array (one transform) runs on the
   threads of its plan; otherwise the lines are spread over the threads. */
template<typename Tplan, typename T, typename T0, typename Exec>
DUCC0_NOINLINE void general_axis(const cfmav<T> &in, const vfmav<T> &out,
  size_t axis, const Tplan &plan, const Tplan &vplan, T0 fct, size_t nthreads,
  const Exec &exec)
  {
  const size_t len = in.shape(axis);
  auto work = [&](Scheduler &sched)
    {
    constexpr auto vlen = fft1d_max_simdlen<T0>;
    constexpr size_t nmax = 64;
    multi_iter<64> it(in, out, axis, sched.num_threads(), sched.thread_num());  // not nmax: MSVC C++17 bug

    // Contiguous complex lines whose plan prefers it (cfftpass::rowwise) are
    // transformed one at a time: faster than SIMD over lines, which needs
    // register transposes here. Single contiguous lines: in place.
    bool rowwise = false;
    if constexpr (is_same_v<T,Cmplx<T0>>) rowwise = vplan.rowwise();
    size_t n_simul, n_bunch;  // (no structured binding: C++17 lambdas cannot capture it)
    tie(n_simul, n_bunch) = line_groups<T0>(in, out, axis, len, sizeof(T),
      2*len*sizeof(T), plan.bufsize()*sizeof(T), rowwise, sched.num_threads()>1);
    bool inplace = (in.stride(axis)==1) && (out.stride(axis)==1) && (n_bunch==1);
    MR_assert(n_bunch<=nmax, "must not happen");
    if (util::trace() && (sched.thread_num()==0))
      util::trace_line("  lines along "+util::axis_info(in, out, axis)+": "
        +((n_simul==1) ? string("one at a time") : "SIMD over "+to_string(n_simul))
        +", "+to_string(n_bunch)+" per bunch"+(inplace ? ", in place" : "")
        +", "+to_string(sched.num_threads())+" threads");
    TmpStorage<T,T0> storage(in.size()/len, len, max(plan.bufsize(),vplan.bufsize()), (n_bunch+vlen-1)/vlen, inplace);

    walk_lines(it, storage, n_simul, n_bunch, [&](auto &st, auto nvec)
      {
      constexpr bool simd = !is_same_v<typename decay_t<decltype(st)>::datatype, T>;
      exec_lines(it, in, out, st, simd ? plan : vplan, exec, fct, nvec, inplace);
      });
    };
  // passed by reference: the closure is too big for std::function's inline storage
  execParallel(util::thread_count(nthreads, in, axis, fft1d_max_simdlen<T0>, sizeof(T)), std::ref(work));
  }

/* c2c along a strided axis as a four-step transform. Along an axis whose
   elements are a multiple of 4 KB apart, each line is read in pieces of a few
   cache lines, which makes the transform memory-bound far above the cost of
   the same transform along a contiguous axis. With n = n1*n2 the transform is
   done in two steps of short lengths, which fit many more lines into the L2
   tiles of general_nd, so the rows are read in long contiguous pieces:
     1. for each j2: transforms of length n1 over the elements j2, j2+n2, ...;
        output k1 is multiplied by w_n^(k1*j2)
     2. transforms of length n2 over consecutive elements
     3. element k1*n2+k2 now holds output k2*n1+k1: the hyperplanes along the
        axis are permuted in place, cycle by cycle
   Measured on a Ryzen 7 7840U with 8 threads: worth it from n=4096 on, and
   only with several threads (one thread is compute-bound and loses). */
template<typename T> size_t fourstep_n1(const fmav_info &in, const fmav_info &out,
  size_t axis, size_t nthreads)
  {
  size_t n = in.shape(axis);
  if ((in.ndim()<2) || (n<4096)) return 0;
  if (util::thread_count(nthreads, in, axis, fft1d_max_simdlen<T>, sizeof(Cmplx<T>))<2) return 0;
  // only at multiples of 4 KB: at 1-2 KB the bunched lines were 1.4-7x faster
  // (4096x64 ... 16384x256 axis 0, 8 threads)
  constexpr ptrdiff_t sz = sizeof(Cmplx<T>);
  if (!(critical_stride(in.stride(axis)*sz, 4096) || critical_stride(out.stride(axis)*sz, 4096)))
    return 0;
  return fourstep_split(n);
  }
// (defined after the transforms of general_nd, which it uses)
struct ExecC2C;
template<typename T> void c2c_fourstep(const cfmav<Cmplx<T>> &in,
  const vfmav<Cmplx<T>> &out, size_t axis, size_t n1, bool forward, T fct,
  size_t nthreads);

/* The transforms along axes, one axis after the other: the first reads in,
   the others work on out in place. c2c along a strided axis may run as a
   four-step transform (fourstep_n1). */
template<typename Tplan, typename T, typename T0, typename Exec>
DUCC0_NOINLINE void general_nd_axes(const cfmav<T> &in, const vfmav<T> &out,
  const shape_t &axes, T0 fct, size_t nthreads, const Exec &exec)
  {
  // a 1-D array: one transform, which gets all threads (its plan knows how many)
  size_t nth1d = (in.ndim()==1) ? util::nthreads_1d(nthreads) : 1;
  // Out of place, an axis that is contiguous in out but not in in goes last
  // (it then reads out), else one that is contiguous in in goes first.
  shape_t ax(axes);
  if ((ax.size()>1) && (in.data()!=out.data()))
    {
    if ((in.stride(ax[0])!=1) && (out.stride(ax[0])==1))
      swap(ax[0], ax.back());
    else
      for (size_t i=1; i<ax.size(); ++i)
        if (in.stride(ax[i])==1)
          { swap(ax[0], ax[i]); break; }
    }
  shared_ptr<Tplan> plan, vplan;
  for (size_t iax=0; iax<ax.size(); ++iax)
    {
    const auto &tin((iax==0) ? in : out);
    if constexpr (is_same_v<Exec,ExecC2C>)  // c2c along a strided axis: see fourstep_n1
      if (size_t n1=fourstep_n1<T0>(tin, out, ax[iax], nthreads))
        {
        if (util::trace())
          util::trace_line(util::axis_info(tin, out, ax[iax])+": c2c_fourstep "
            +to_string(n1)+"x"+to_string(tin.shape(ax[iax])/n1));
        c2c_fourstep<T0>(tin, out, ax[iax], n1, exec.forward, fct, nthreads);
        fct = T0(1);
        continue;
        }
    size_t len=in.shape(ax[iax]);
    if ((!plan) || (len!=plan->length()))
      {
      plan = get_plan<Tplan>(len, in.ndim()==1, nth1d);
      vplan = (in.ndim()==1) ? plan : get_plan<Tplan>(len, true);
      }
    if (util::trace())
      util::trace_line((vplan==plan) ? util::axis_info(tin, out, ax[iax])+": "+plan->describe()
        : describe_tree(util::axis_info(tin, out, ax[iax])+":",
          {"SIMD over lines: "+plan->describe(), "single lines: "+vplan->describe()}));
    general_axis(tin, out, ax[iax], *plan, *vplan, fct, nthreads, exec);
    fct = T0(1); // factor has been applied, use 1 for remaining axes
    }
  }
/* Calls for contiguous 1-D arrays are inlined into callers. */
template<typename Tplan, typename T, typename T0, typename Exec>
void general_nd(const cfmav<T> &in, const vfmav<T> &out,
  const shape_t &axes, T0 fct, size_t nthreads, const Exec &exec)
  {
  if ((in.ndim()!=1)||(in.stride(0)!=1)||(out.stride(0)!=1))
    return general_nd_axes<Tplan>(in, out, axes, fct, nthreads, exec);
  auto plan = get_plan<Tplan>(in.shape(0), true, util::nthreads_1d(nthreads));
  if (util::trace())
    util::trace_line("1-D contiguous, length "+to_string(in.shape(0))+", "
      +to_string(nthreads)+" threads: "+plan->describe());
  exec.exec_simple(in.data(), out.data(), *plan, fct);
  }

/* Transforms one line, or one SIMD group of lines, at buf (scratch space tmp)
   with the plan's own arguments args: plan.exec, the result is at the
   returned pointer (buf or in tmp), or, if copyback, plan.exec_copyback, the
   result is at buf. */
template<typename Tplan, typename T, typename T0, typename... Args> DUCC0_ALWAYS_INLINE T *exec_line(
  const Tplan &plan, T *buf, T *tmp, T0 fct, bool copyback, Args... args)
  {
  if (!copyback) return plan.exec(buf, tmp, fct, args...);
  plan.exec_copyback(buf, tmp, fct, args...);
  return buf;
  }

/* The transforms of general_nd: operator() transforms a line (see exec_line),
   exec_simple a single contiguous 1-D array. */
struct ExecC2C
  {
  bool forward;

  template <typename T0, typename T> T *operator()(const pocketfft_c<T0> &plan, T *buf, T *tmp,
    T0 fct, bool copyback) const
    { return exec_line(plan, buf, tmp, fct, copyback, forward); }
  template <typename T0> DUCC0_NOINLINE void exec_simple (
    const Cmplx<T0> *in, Cmplx<T0> *out, const pocketfft_c<T0> &plan, T0 fct) const
    { plan.exec_oop(in, out, fct, forward); }
  };

/* ExecC2C, with output k of every line multiplied by tw[k] afterwards (the
   twiddles of the first step of c2c_fourstep) */
template<typename T0> struct ExecC2CTw
  {
  bool forward;
  const vector<Cmplx<T0>> &w;

  template <typename T> DUCC0_ALWAYS_INLINE void twiddle(T *p, size_t n) const
    {
    if (forward)
      for (size_t k=0; k<n; ++k) p[k] = p[k].template special_mul<true>(w[k]);
    else
      for (size_t k=0; k<n; ++k) p[k] = p[k].template special_mul<false>(w[k]);
    }
  template <typename T> T *operator()(const pocketfft_c<T0> &plan, T *buf, T *tmp,
    T0 fct, bool copyback) const
    {
    auto res = exec_line(plan, buf, tmp, fct, copyback, forward);
    twiddle(res, plan.length());
    return res;
    }
  DUCC0_NOINLINE void exec_simple (
    const Cmplx<T0> *in, Cmplx<T0> *out, const pocketfft_c<T0> &plan, T0 fct) const
    {
    if (in!=out) copy_n(in, plan.length(), out);
    plan.exec(out, fct, forward);
    twiddle(out, plan.length());
    }
  };

template<typename T> void c2c_fourstep(const cfmav<Cmplx<T>> &in,
  const vfmav<Cmplx<T>> &out, size_t axis, size_t n1, bool forward, T fct,
  size_t nthreads)
  {
  const size_t n=in.shape(axis), n2=n/n1, nd=in.ndim();
  const ptrdiff_t si=in.stride(axis), so=out.stride(axis);
  // step 1
  UnityRoots<T,Cmplx<T>> roots(n);
  shape_t shp1(in.shape());
  shp1[axis] = n1;
  auto stri(in.stride()), stro(out.stride());
  stri[axis] = si*ptrdiff_t(n2);
  stro[axis] = so*ptrdiff_t(n2);
  vector<Cmplx<T>> tw(n1);
  for (size_t j2=0; j2<n2; ++j2)
    {
    for (size_t k1=0; k1<n1; ++k1) tw[k1] = roots[k1*j2];
    cfmav<Cmplx<T>> sub_in(in.data()+ptrdiff_t(j2)*si, shp1, stri);
    vfmav<Cmplx<T>> sub_out(out.data()+ptrdiff_t(j2)*so, shp1, stro);
    general_nd<pocketfft_c<T>>(sub_in, sub_out, {axis}, fct, nthreads, ExecC2CTw<T>{forward, tw});
    }
  // step 2: the axis split into (n1, n2), transforms along the second part
  shape_t shp2;
  auto str2 = out.stride();
  str2.clear();
  for (size_t i=0; i<nd; ++i)
    {
    if (i==axis)
      { shp2.push_back(n1); str2.push_back(so*ptrdiff_t(n2)); shp2.push_back(n2); str2.push_back(so); }
    else
      { shp2.push_back(out.shape(i)); str2.push_back(out.stride(i)); }
    }
  vfmav<Cmplx<T>> v2(out.data(), shp2, str2);
  general_nd<pocketfft_c<T>>(cfmav<Cmplx<T>>(v2), v2, {axis+1}, T(1), nthreads, ExecC2C{forward});
  // step 3: hyperplane j must receive the content of plane src(j)
  auto src = [n1,n2](size_t j) { return (j%n1)*n2 + j/n1; };
  vector<size_t> leaders;  // smallest index of every cycle of length > 1
  for (size_t i=0; i<n; ++i)
    {
    size_t j=src(i);
    while (j>i) j=src(j);
    if ((j==i) && (src(i)!=i)) leaders.push_back(i);
    }
  shape_t shpp;
  auto strp = out.stride();
  strp.clear();
  for (size_t i=0; i<nd; ++i)
    if (i!=axis) { shpp.push_back(out.shape(i)); strp.push_back(out.stride(i)); }
  auto plane = [&](size_t j) { return vfmav<Cmplx<T>>(out.data()+ptrdiff_t(j)*so, shpp, strp); };
  auto assign = [](Cmplx<T> &a, const Cmplx<T> &b) { a=b; };
  execDynamic(leaders.size(), nthreads, 1, [&](Scheduler &sched)
    {
    vfmav<Cmplx<T>> tmp(shpp);
    while (auto rng=sched.getNext())
      for (auto c=rng.lo; c<rng.hi; ++c)
        {
        size_t i0=leaders[c], j=i0;
        mav_apply(assign, 1, tmp, plane(i0));
        for (size_t s2=src(j); s2!=i0; j=s2, s2=src(j))
          mav_apply(assign, 1, plane(j), plane(s2));
        mav_apply(assign, 1, plane(j), tmp);
        }
    });
  }

struct [[maybe_unused]] ExecHartley
  {
  template <typename T0, typename T> T *operator()(const pocketfft_hartley<T0> &plan, T *buf,
    T *tmp, T0 fct, bool copyback) const
    { return exec_line(plan, buf, tmp, fct, copyback); }
  template <typename T0> DUCC0_NOINLINE void exec_simple (
    const T0 *in, T0 *out, const pocketfft_hartley<T0> &plan, T0 fct) const
    {
    if (in!=out) copy_n(in, plan.length(), out);
    plan.exec(out, fct);
    }
  };

struct [[maybe_unused]] ExecFHT
  {
  template <typename T0, typename T> T *operator()(const pocketfft_fht<T0> &plan, T *buf,
    T *tmp, T0 fct, bool copyback) const
    { return exec_line(plan, buf, tmp, fct, copyback); }
  template <typename T0> DUCC0_NOINLINE void exec_simple (
    const T0 *in, T0 *out, const pocketfft_fht<T0> &plan, T0 fct) const
    {
    if (in!=out) copy_n(in, plan.length(), out);
    plan.exec(out, fct);
    }
  };

struct [[maybe_unused]] ExecFFTW
  {
  bool forward;

  template <typename T0, typename T> T *operator()(const pocketfft_fftw<T0> &plan, T *buf,
    T *tmp, T0 fct, bool copyback) const
    { return exec_line(plan, buf, tmp, fct, copyback, forward); }
  template <typename T0> DUCC0_NOINLINE void exec_simple (
    const T0 *in, T0 *out, const pocketfft_fftw<T0> &plan, T0 fct) const
    {
    if (in!=out) copy_n(in, plan.length(), out);
    plan.exec(out, fct, forward);
    }
  };

struct ExecDcst
  {
  bool ortho;
  int type;
  bool cosine;

  template <typename T0, typename T, typename Tplan> T *operator()(const Tplan &plan, T *buf,
    T *tmp, T0 fct, bool copyback) const
    { return exec_line(plan, buf, tmp, fct, copyback, ortho, type, cosine); }
  template <typename T0, typename Tplan> DUCC0_NOINLINE void exec_simple (
    const T0 *in, T0 *out, const Tplan &plan, T0 fct) const
    {
    if (in!=out) copy_n(in, plan.length(), out);
    plan.exec(out, fct, ortho, type, cosine);
    }
  };

/* r2c and c2r along one axis. Lines are gathered into buffers as in
   general_nd (SIMD over lv lines, at a critical stride in L2-sized tiles),
   and the copies use the fast paths of copy_input/copy_output. The real line
   of a group starts one element into its data buffer: read from the start of
   the buffer, the halfcomplex result (r0, r1, i1, r2, i2, ...) is then the
   complex line of numpy layout, once r0 has moved one element to the front
   (and the imaginary parts of elements 0 and, for even len, len/2 are zero),
   so that no repacking pass is needed. Single contiguous lines are
   transformed in the arrays, in numpy layout. */
template<bool r2c, typename T, typename Tin, typename Tout> DUCC0_NOINLINE void general_r2c_c2r(
  const cfmav<Tin> &in, const vfmav<Tout> &out, size_t axis, bool forward, T fct,
  size_t nthreads)
  {
  size_t len = r2c ? in.shape(axis) : out.shape(axis);
  auto plan = get_plan<pocketfft_r<T>>(len, in.ndim()==1, (in.ndim()==1) ? util::nthreads_1d(nthreads) : 1);
  if ((in.ndim()==1) && (in.stride(0)==1) && (out.stride(0)==1))  // directly in numpy layout?
    {
    if (util::trace())
      util::trace_line(string(r2c ? "r2c" : "c2r")+" 1-D contiguous, length "+to_string(len)
        +", "+to_string(nthreads)+" threads: "+plan->describe());
    if constexpr (r2c) plan->exec_r2c(in.data(), out.data(), fct, forward);
    else plan->exec_c2r(in.data(), out.data(), fct, forward);
    return;
    }
  size_t blen = len+2+(len&1);  // len plus an element before and after; even
  // the lines are walked as in general_axis: single lines on the vectorised plan
  auto splan = (in.ndim()==1) ? plan : get_plan<pocketfft_r<T>>(len, true);
  if (util::trace())
    {
    string head = string(r2c ? "r2c " : "c2r ")+util::axis_info(in, out, axis)+":";
    util::trace_line((splan==plan) ? head+" "+plan->describe() : describe_tree(head,
      {"SIMD over lines: "+plan->describe(), "single lines: "+splan->describe()}));
    }
  auto work = [&](Scheduler &sched) {
    constexpr auto vlen = fft1d_max_simdlen<T>;
    size_t n_simul, n_bunch;
    tie(n_simul, n_bunch) = line_groups<T>(in, out, axis, len, sizeof(T), blen*sizeof(T),
      plan->bufsize()*sizeof(T), splan->rowwise(), sched.num_threads()>1);
    if (util::trace() && (sched.thread_num()==0))
      util::trace_line("  lines: "+((n_simul==1) ? string("one at a time") : "SIMD over "
        +to_string(n_simul))+", "+to_string(n_bunch)+" per bunch, "
        +to_string(sched.num_threads())+" threads");
    // the transform buffer one element larger on each side: wherever the plan leaves
    // the result, the element before and after it can be written
    TmpStorage<T,T> storage(in.size()/in.shape(axis), blen, max(plan->bufsize(), splan->bufsize())+2,
      (n_bunch+vlen-1)/vlen, false);
    multi_iter<64> it(in, out, axis, sched.num_threads(), sched.thread_num());
    walk_lines(it, storage, n_simul, n_bunch, [&](auto &st, auto nvec)
      {
      using T2 = typename decay_t<decltype(st)>::datatype;
      const auto &lplan = is_same_v<T2,T> ? *splan : *plan;
      if constexpr (is_same_v<T2,T>)  // a single contiguous line: in the arrays
        if ((nvec==1) && (it.stride_in()==1) && (it.stride_out()==1))
          {
          if constexpr (r2c) lplan.exec_r2c(&in.raw(it.iofs(0)), &out.raw(it.oofs(0)), fct, forward);
          else lplan.exec_c2r(&in.raw(it.iofs(0)), &out.raw(it.oofs(0)), fct, forward);
          return;
          }
      T2 *dbuf=st.dataBuf(), *tbuf=st.transformBuf()+1;
      size_t dstr=st.data_stride();
      // fct on the halfcomplex line p (index 0 and the real parts), fi on the imaginary parts
      const T fi = (r2c==forward) ? fct : -fct;
      auto scale = [&](T2 *p)
        {
        if ((fct==T(1)) && (fi==T(1))) return;
        p[0] *= fct;
        size_t i=1;
        for (; i+1<len; i+=2) { p[i]*=fct; p[i+1]*=fi; }
        if (i<len) p[i] *= fct;
        };
      if constexpr (r2c)
        {
        copy_input(it, in, dbuf+1, nvec, dstr);
        T2 *res = dbuf+1;
        for (size_t k=0; k<nvec; ++k)
          {
          // a single group from wherever the plan left it (the element before is free)
          if (nvec==1) res = lplan.exec(res, tbuf, T(1), true);
          else lplan.exec_copyback(dbuf+k*dstr+1, tbuf, T(1), true);
          T2 *r = (nvec==1) ? res : dbuf+k*dstr+1;
          scale(r);
          r[-1] = r[0];  // halfcomplex -> numpy layout, see above
          r[0] = T2(0);
          if ((len&1)==0) r[len] = T2(0);
          }
        copy_output(it, reinterpret_cast<Cmplx<T2> *>(((nvec==1) ? res : dbuf+1)-1), out, nvec, dstr/2);
        }
      else
        {
        copy_input(it, in, reinterpret_cast<Cmplx<T2> *>(dbuf), nvec, dstr/2);
        T2 *res = dbuf+1;
        for (size_t k=0; k<nvec; ++k)
          {
          T2 *db = dbuf+k*dstr+1;
          db[0] = db[-1];  // numpy layout -> halfcomplex, see above
          scale(db);
          if (nvec==1)  // copy the result out from wherever the plan left it
            res = lplan.exec(db, tbuf, T(1), false);
          else
            lplan.exec_copyback(db, tbuf, T(1), false);
          }
        copy_output(it, res, out, nvec, dstr);
        }
      });
    };
  execParallel(util::thread_count(nthreads, in, axis, fft1d_max_simdlen<T>, sizeof(Tin)), std::ref(work));
  }
template<typename T> DUCC0_NOINLINE void general_r2c(
  const cfmav<T> &in, const vfmav<Cmplx<T>> &out, size_t axis, bool forward, T fct,
  size_t nthreads)
  { general_r2c_c2r<true,T>(in, out, axis, forward, fct, nthreads); }
template<typename T> DUCC0_NOINLINE void general_c2r(
  const cfmav<Cmplx<T>> &in, const vfmav<T> &out, size_t axis, bool forward, T fct,
  size_t nthreads)
  { general_r2c_c2r<false,T>(in, out, axis, forward, fct, nthreads); }

struct ExecR2R
  {
  bool r2c, forward;

  template <typename T0, typename T> T *operator()(const pocketfft_r<T0> &plan, T *buf, T *tmp,
    T0 fct, bool copyback) const
    {
    if ((!r2c) && forward)
      for (size_t i=2; i<plan.length(); i+=2)
        buf[i] = -buf[i];
    auto res = exec_line(plan, buf, tmp, fct, copyback, r2c);
    if (r2c && (!forward))
      for (size_t i=2; i<plan.length(); i+=2)
        res[i] = -res[i];
    return res;
    }
  template <typename T0> DUCC0_NOINLINE void exec_simple (
    const T0 *in, T0 *out, const pocketfft_r<T0> &plan, T0 fct) const
    {
    if (in!=out) copy_n(in, plan.length(), out);
    if ((!r2c) && forward)
      for (size_t i=2; i<plan.length(); i+=2)
        out[i] = -out[i];
    plan.exec(out, fct, r2c);
    if (r2c && (!forward))
      for (size_t i=2; i<plan.length(); i+=2)
        out[i] = -out[i];
    }
  };

/* A single transform of length n=n1*n2 in four steps (Bailey). With the
   input viewed as an n1 x n2 array (j1*n2+j2 at (j1,j2)):
     1. transforms of length n1 along the columns,
     2. element (k1,j2) multiplied by w_n^(k1*j2),
     3. transforms of length n2 along the rows, written transposed: output
        k1+n1*k2 is element (k1,k2).
   Steps 1 and 3 run through general_axis (SIMD over lines, in tiles at a
   critical stride, on all threads); their plans come from make_pass, too.
   Scalar data only (make_pass uses it only with vectorize). */
template<typename Tfs> class cfftp_fourstep: public cfftpass<Tfs>
  {
  private:
    using typename cfftpass<Tfs>::Tcs;
    size_t n1, n2;
    shared_ptr<pocketfft_c<Tfs>> plan1, plan2, vplan2;  // columns, rows, single rows
    Troots<Tfs> roots;
    size_t rfct;

    // in to out (in==out is allowed) via tmp (n values), scaled by fct
    template<bool fwd> void run(const Tcs *in, Tcs *out, Tcs *tmp, Tfs fct, size_t nthreads) const
      {
      vfmav<Tcs> mid(tmp, {n1, n2});
      general_axis(cfmav<Tcs>(in, {n1, n2}), mid, 0, *plan1, *plan1, fct, nthreads, ExecC2C{fwd});
      execStatic(n1, nthreads, 0, [&](Scheduler &sched)
        {
        while (auto rng=sched.getNext())
          for (auto k1=rng.lo; k1<rng.hi; ++k1)
            for (size_t j2=1; j2<n2; ++j2)
              tmp[k1*n2+j2] = tmp[k1*n2+j2].template special_mul<fwd>((*roots)[rfct*k1*j2]);
        });
      general_axis(cfmav<Tcs>(mid), vfmav<Tcs>(out, {n1, n2}, {1, ptrdiff_t(n1)}), 1,
        *plan2, *vplan2, Tfs(1), nthreads, ExecC2C{fwd});
      }
    virtual void *vexec(const type_index &ti, void *in, void *copy, void * /*buf*/,
      bool fwd, size_t nthreads) const
      {
      static const auto tics = tidx<Tcs *>();
      MR_assert(ti==tics, "cfftp_fourstep: scalar data only");
      auto in1 = static_cast<Tcs *>(in), tmp = static_cast<Tcs *>(copy);
      fwd ? run<true>(in1, in1, tmp, Tfs(1), nthreads) : run<false>(in1, in1, tmp, Tfs(1), nthreads);
      return in1;
      }

  public:
    cfftp_fourstep(size_t n1_, size_t n2_, const Troots<Tfs> &roots_)
      : n1(n1_), n2(n2_), plan1(make_shared<pocketfft_c<Tfs>>(n1)),
        plan2(make_shared<pocketfft_c<Tfs>>(n2)),
        vplan2(make_shared<pocketfft_c<Tfs>>(n2, true)), roots(roots_),
        rfct(roots->size()/(n1*n2))
      { MR_assert(roots->size()==n1*n2*rfct, "mismatch"); }

    virtual size_t bufsize() const { return 0; }
    virtual bool needs_copy() const { return true; }
    virtual bool threaded() const { return true; }
    virtual size_t footprint() const
      { return plan1->footprint() + plan2->footprint() + vplan2->footprint(); }
    virtual string describe() const
      {
      return describe_tree("cfftp_fourstep("+to_string(n1)+"x"+to_string(n2)+")", {"columns: "
        +plan1->describe(), "rows: "+plan2->describe(), "single rows: "+vplan2->describe()});
      }
    virtual bool exec_oop(const Tcs *in, Tcs *out, Tcs *buf, Tfs fct, bool fwd, size_t nthreads) const
      {
      fwd ? run<true>(in, out, buf, fct, nthreads) : run<false>(in, out, buf, fct, nthreads);
      return true;
      }
  };

} // unnamed namespace

template<typename T> DUCC0_NOINLINE void c2c(const cfmav<complex<T>> &in,
  const vfmav<complex<T>> &out, const shape_t &axes, bool forward,
  T fct, size_t nthreads)
  {
  util::sanity_check_onetype(in, out, in.data()==out.data(), axes);
  if (in.size()==0) return;
  const auto &in2(reinterpret_cast<const cfmav<Cmplx<T> >&>(in));
  const auto &out2(reinterpret_cast<const vfmav<Cmplx<T> >&>(out));
  general_nd<pocketfft_c<T>>(in2, out2, axes, fct, nthreads, ExecC2C{forward});
  }

template<typename T> DUCC0_NOINLINE void dct(const cfmav<T> &in, const vfmav<T> &out,
  const shape_t &axes, int type, T fct, bool ortho, size_t nthreads)
  {
  if ((type<1) || (type>4)) throw invalid_argument("invalid DCT type");
  util::sanity_check_onetype(in, out, in.data()==out.data(), axes);
  if (in.size()==0) return;
  const ExecDcst exec{ortho, type, true};
  if (type==1)
    general_nd<T_dct1<T>>(in, out, axes, fct, nthreads, exec);
  else if (type==4)
    general_nd<T_dcst4<T>>(in, out, axes, fct, nthreads, exec);
  else
    general_nd<T_dcst23<T>>(in, out, axes, fct, nthreads, exec);
  }

template<typename T> DUCC0_NOINLINE void dst(const cfmav<T> &in, const vfmav<T> &out,
  const shape_t &axes, int type, T fct, bool ortho, size_t nthreads)
  {
  if ((type<1) || (type>4)) throw invalid_argument("invalid DST type");
  util::sanity_check_onetype(in, out, in.data()==out.data(), axes);
  if (in.size()==0) return;
  const ExecDcst exec{ortho, type, false};
  if (type==1)
    general_nd<T_dst1<T>>(in, out, axes, fct, nthreads, exec);
  else if (type==4)
    general_nd<T_dcst4<T>>(in, out, axes, fct, nthreads, exec);
  else
    general_nd<T_dcst23<T>>(in, out, axes, fct, nthreads, exec);
  }

template<typename T> DUCC0_NOINLINE void r2c(const cfmav<T> &in,
  const vfmav<complex<T>> &out, size_t axis, bool forward, T fct,
  size_t nthreads)
  {
  bool inplace = in.data() == reinterpret_cast<const T*>(out.data());
  util::sanity_check_cr(out, in, inplace, axis);
  if (in.size()==0) return;
  const auto &out2(reinterpret_cast<const vfmav<Cmplx<T>>&>(out));
  general_r2c(in, out2, axis, forward, fct, nthreads);
  }

template<typename T> DUCC0_NOINLINE void r2c(const cfmav<T> &in,
  const vfmav<complex<T>> &out, const shape_t &axes,
  bool forward, T fct, size_t nthreads)
  {
  if (axes.size()==1)  // (checks once)
    return r2c(in, out, axes[0], forward, fct, nthreads);
  bool inplace = in.data() == reinterpret_cast<const T*>(out.data());
  util::sanity_check_cr(out, in, inplace, axes);
  if (in.size()==0) return;
  r2c(in, out, axes.back(), forward, fct, nthreads);

  auto newaxes = shape_t{axes.begin(), --axes.end()};
  c2c(out, out, newaxes, forward, T(1), nthreads);
  }

template<typename T> DUCC0_NOINLINE void c2r(const cfmav<complex<T>> &in,
  const vfmav<T> &out,  size_t axis, bool forward, T fct, size_t nthreads)
  {
  bool inplace = reinterpret_cast<const T*>(in.data()) == out.data();
  util::sanity_check_cr(in, out, inplace, axis);
  if (in.size()==0) return;
  const auto &in2(reinterpret_cast<const cfmav<Cmplx<T>>&>(in));
  general_c2r(in2, out, axis, forward, fct, nthreads);
  }

template<typename T> DUCC0_NOINLINE void c2r_mut(const vfmav<complex<T>> &in,
  const vfmav<T> &out, const shape_t &axes, bool forward, T fct,
  size_t nthreads)
  {
  if (axes.size()==1)
    return c2r(in, out, axes[0], forward, fct, nthreads);
  bool inplace = reinterpret_cast<const T*>(in.data()) == out.data();
  util::sanity_check_cr(in, out, inplace, axes);
  if (in.size()==0) return;
  auto newaxes = shape_t{axes.begin(), --axes.end()};
  c2c(in, in, newaxes, forward, T(1), nthreads);
  c2r(in, out, axes.back(), forward, fct, nthreads);
  }

template<typename T> DUCC0_NOINLINE void c2r(const cfmav<complex<T>> &in,
  const vfmav<T> &out, const shape_t &axes, bool forward, T fct,
  size_t nthreads)
  {
  if (axes.size()==1)
    return c2r(in, out, axes[0], forward, fct, nthreads);
  bool inplace = reinterpret_cast<const T*>(in.data()) == out.data();
  util::sanity_check_cr(in, out, inplace, axes);
  if (in.size()==0) return;
  if (inplace)  // OK, we can overwrite the complex array after all
    {
    vfmav<complex<T>> in2(const_cast<complex<T> *>(in.data()), in.shape(), in.stride());
    return c2r_mut(in2, out, axes, forward, fct, nthreads);
    }
  auto atmp(vfmav<complex<T>>::build_noncritical(in.shape(), PAGE_IN(nthreads)));
  auto newaxes = shape_t{axes.begin(), --axes.end()};
  c2c(in, atmp, newaxes, forward, T(1), nthreads);
  c2r(atmp, out, axes.back(), forward, fct, nthreads);
  }

template<typename T> DUCC0_NOINLINE void r2r_fftpack(const cfmav<T> &in,
  const vfmav<T> &out, const shape_t &axes, bool real2hermitian, bool forward,
  T fct, size_t nthreads)
  {
  util::sanity_check_onetype(in, out, in.data()==out.data(), axes);
  if (in.size()==0) return;
  general_nd<pocketfft_r<T>>(in, out, axes, fct, nthreads,
    ExecR2R{real2hermitian, forward});
  }

template<typename T> DUCC0_NOINLINE void r2r_fftw(const cfmav<T> &in,
  const vfmav<T> &out, const shape_t &axes, bool forward,
  T fct, size_t nthreads)
  {
  util::sanity_check_onetype(in, out, in.data()==out.data(), axes);
  if (in.size()==0) return;
  general_nd<pocketfft_fftw<T>>(in, out, axes, fct, nthreads,
    ExecFFTW{forward});
  }

template<typename T> DUCC0_NOINLINE void r2r_separable_hartley(const cfmav<T> &in,
  const vfmav<T> &out, const shape_t &axes, T fct, size_t nthreads)
  {
  util::sanity_check_onetype(in, out, in.data()==out.data(), axes);
  if (in.size()==0) return;
  general_nd<pocketfft_hartley<T>>(in, out, axes, fct, nthreads,
    ExecHartley{});
  }

template<typename T> DUCC0_NOINLINE void r2r_separable_fht(const cfmav<T> &in,
  const vfmav<T> &out, const shape_t &axes, T fct, size_t nthreads)
  {
  util::sanity_check_onetype(in, out, in.data()==out.data(), axes);
  if (in.size()==0) return;
  general_nd<pocketfft_fht<T>>(in, out, axes, fct, nthreads,
    ExecFHT{});
  }

namespace {

template<typename T> [[maybe_unused]] void oscarize(const vfmav<T> &data, size_t ax0, size_t ax1,
  size_t nthreads)
  {
  auto nu=data.shape(ax0), nv=data.shape(ax1);
  if ((nu<3)||(nv<3)) return;
  vector<slice> slc(data.ndim());
  slc[ax0] = slice(1,(nu+1)/2);
  slc[ax1] = slice(1,(nv+1)/2);
  auto all = data.subarray(slc);
  slc[ax0] = slice(nu-1,nu/2,-1);
  auto ahl = data.subarray(slc);
  slc[ax1] = slice(nv-1,nv/2,-1);
  auto ahh = data.subarray(slc);
  slc[ax0] = slice(1,(nu+1)/2);
  auto alh = data.subarray(slc);
  mav_apply([](T &ll, T &hl, T &hh, T &lh)
    {
    T tll=ll, thl=hl, tlh=lh, thh=hh;
    T v = T(0.5)*(tll+tlh+thl+thh);
    ll = v-thh;
    hl = v-tlh;
    lh = v-thl;
    hh = v-tll;
    }, nthreads, all, ahl, ahh, alh);
  }

} // unnamed namespace

template<typename T> void r2r_genuine_hartley(const cfmav<T> &in,
  const vfmav<T> &out, const shape_t &axes, T fct, size_t nthreads)
  {
  if (axes.size()==1)
    return r2r_separable_hartley(in, out, axes, fct, nthreads);
  if (axes.size()==2)
    {
    r2r_separable_hartley(in, out, axes, fct, nthreads);
    oscarize(out, axes[0], axes[1], nthreads);
    return;
    }
  util::sanity_check_onetype(in, out, in.data()==out.data(), axes);
  if (in.size()==0) return;
  shape_t tshp(in.shape());
  tshp[axes.back()] = tshp[axes.back()]/2+1;
  auto atmp(vfmav<complex<T>>::build_noncritical(tshp, PAGE_IN(nthreads)));
  r2c(in, atmp, axes, true, fct, nthreads);
  hermiteHelper(0, 0, 0, 0, atmp, out, axes, [](const complex<T> &c, T &r0, T &r1)
    {
    auto ccopy = c;
    r0 = ccopy.real()+ccopy.imag();
    r1 = ccopy.real()-ccopy.imag();
    }, nthreads);
  }

template<typename T> void r2r_genuine_fht(const cfmav<T> &in,
  const vfmav<T> &out, const shape_t &axes, T fct, size_t nthreads)
  {
  if (axes.size()==1)
    return r2r_separable_fht(in, out, axes, fct, nthreads);
  if (axes.size()==2)
    {
    r2r_separable_fht(in, out, axes, fct, nthreads);
    oscarize(out, axes[0], axes[1], nthreads);
    return;
    }
  util::sanity_check_onetype(in, out, in.data()==out.data(), axes);
  if (in.size()==0) return;
  shape_t tshp(in.shape());
  tshp[axes.back()] = tshp[axes.back()]/2+1;
  auto atmp(vfmav<complex<T>>::build_noncritical(tshp, PAGE_IN(nthreads)));
  r2c(in, atmp, axes, true, fct, nthreads);
  hermiteHelper(0, 0, 0, 0, atmp, out, axes, [](const complex<T> &c, T &r0, T &r1)
    {
    auto ccopy = c;
    r0 = ccopy.real()-ccopy.imag();
    r1 = ccopy.real()+ccopy.imag();
    }, nthreads);
  }

namespace {

template<typename Tplan, typename T0, typename T, typename Exec>
 [[maybe_unused]] DUCC0_NOINLINE void general_convolve_axis(const cfmav<T> &in, const vfmav<T> &out,
  const size_t axis, const cmav<T,1> &kernel, size_t nthreads,
  const Exec &exec)
  {
  size_t l_in=in.shape(axis), l_out=out.shape(axis);
  MR_assert(kernel.size()==l_in, "bad kernel size");
  auto plan1 = get_plan<Tplan>(l_in, in.ndim()==1);
  auto plan2 = get_plan<Tplan>(l_out, in.ndim()==1);
  size_t bufsz = max(plan1->bufsize(), plan2->bufsize());

  vmav<T,1> fkernel({kernel.shape(0)}, UNINITIALIZED);
  for (size_t i=0; i<kernel.shape(0); ++i)
    fkernel(i) = kernel(i);
  plan1->exec(fkernel.data(), T0(1)/T0(l_in), true);

  auto work = [&](Scheduler &sched) {
      constexpr auto vlen = fft1d_max_simdlen<T0>;
      TmpStorage<T,T0> storage(in.size()/l_in, l_in+l_out, bufsz, 1, false);
      // not multi_iter<vlen>: MSVC C++17 bug with constexpr locals in nested lambdas
      multi_iter<fft1d_max_simdlen<T0>> it(in, out, axis, sched.num_threads(), sched.thread_num());
      walk_lines(it, storage, vlen, vlen, [&](auto &st, auto)
        { exec(it, in, out, st, *plan1, *plan2, fkernel); });
    };
  execParallel(util::thread_count(nthreads, in, axis, fft1d_max_simdlen<T0>, sizeof(T)), std::ref(work));
  }

struct [[maybe_unused]] ExecConv1R
  {
  template <typename T0, typename Tstorage, typename Titer> void operator() (
    const Titer &it, const cfmav<T0> &in, const vfmav<T0> &out,
    Tstorage &storage, const pocketfft_r<T0> &plan1, const pocketfft_r<T0> &plan2,
    const cmav<T0,1> &fkernel) const
    {
    using T = typename Tstorage::datatype;
    size_t l_in = plan1.length(),
           l_out = plan2.length(),
           l_min = std::min(l_in, l_out);
    T *buf1=storage.transformBuf(), *buf2=storage.dataBuf();
    copy_input(it, in, buf2);
    plan1.exec_copyback(buf2, buf1, T0(1), true);
    auto res = buf2;
    {
    res[0] *= fkernel(0);
    size_t i;
    for (i=1; 2*i<l_min; ++i)
      {
      Cmplx<T> t1(res[2*i-1], res[2*i]);
      Cmplx<T0> t2(fkernel(2*i-1), fkernel(2*i));
      auto t3 = t1*t2;
      res[2*i-1] = t3.r;
      res[2*i] = t3.i;
      }
    if (2*i==l_min)
      {
      if (l_min<l_out) // padding
        res[2*i-1] *= fkernel(2*i-1)*T0(0.5);
      else if (l_min<l_in) // truncation
        {
        Cmplx<T> t1(res[2*i-1], res[2*i]);
        Cmplx<T0> t2(fkernel(2*i-1), fkernel(2*i));
        res[2*i-1] = (t1*t2).r*T0(2);
        }
      else
        res[2*i-1] *= fkernel(2*i-1);
      }
    }
    for (size_t i=l_in; i<l_out; ++i) res[i] = T(0);
    res = plan2.exec(res, buf1, T0(1), false);
    copy_output(it, res, out);
    }
  };
struct [[maybe_unused]] ExecConv1C
  {
  template <typename T0, typename Tstorage, typename Titer> void operator() (
    const Titer &it, const cfmav<Cmplx<T0>> &in, const vfmav<Cmplx<T0>> &out,
    Tstorage &storage, const pocketfft_c<T0> &plan1, const pocketfft_c<T0> &plan2,
    const cmav<Cmplx<T0>,1> &fkernel) const
    {
    using T = typename Tstorage::datatype;
    size_t l_in = plan1.length(),
           l_out = plan2.length(),
           l_min = std::min(l_in, l_out);
    T *buf1=storage.transformBuf(), *buf2=storage.dataBuf();
    copy_input(it, in, buf2);
    auto res = plan1.exec(buf2, buf1, T0(1), true);
    auto res2 = buf2+l_in;
    {
    res2[0] = res[0]*fkernel(0);
    size_t i;
    for (i=1; 2*i<l_min; ++i)
      {
      res2[i] = res[i]*fkernel(i);
      res2[l_out-i] = res[l_in-i]*fkernel(l_in-i);
      }
    if (2*i==l_min)
      {
      if (l_min<l_out) // padding
        res2[l_out-i] = res2[i] = res[i]*fkernel(i)*T0(.5);
      else if (l_min<l_in) // truncation
        res2[i] = res[i]*fkernel(i) + res[l_in-i]*fkernel(l_in-i);
      else
        res2[i] = res[i]*fkernel(i);
      ++i;
      }
    for (; 2*i<=l_out; ++i)
      res2[i] = res2[l_out-i] = T(0,0);
    }
    res = plan2.exec(res2, buf1, T0(1), false);
    copy_output(it, res, out);
    }
  };

} // unnamed namespace

template<typename T> DUCC0_NOINLINE void convolve_axis(const cfmav<T> &in,
  const vfmav<T> &out, size_t axis, const cmav<T,1> &kernel, size_t nthreads)
  {
  MR_assert(axis<in.ndim(), "bad axis number");
  MR_assert(in.ndim()==out.ndim(), "dimensionality mismatch");
  if (in.data()==out.data())
    MR_assert(in.stride()==out.stride(), "strides mismatch");
  for (size_t i=0; i<in.ndim(); ++i)
    if (i!=axis)
      MR_assert(in.shape(i)==out.shape(i), "shape mismatch");
  if (in.size()==0 || out.size()==0) return;
  general_convolve_axis<pocketfft_r<T>, T>(in, out, axis, kernel, nthreads,
    ExecConv1R());
  }
template<typename T> DUCC0_NOINLINE void convolve_axis(const cfmav<complex<T>> &in,
  const vfmav<complex<T>> &out, size_t axis, const cmav<complex<T>,1> &kernel,
  size_t nthreads)
  {
  MR_assert(axis<in.ndim(), "bad axis number");
  MR_assert(in.ndim()==out.ndim(), "dimensionality mismatch");
  if (in.data()==out.data())
    MR_assert(in.stride()==out.stride(), "strides mismatch");
  for (size_t i=0; i<in.ndim(); ++i)
    if (i!=axis)
      MR_assert(in.shape(i)==out.shape(i), "shape mismatch");
  if (in.size()==0 || out.size()==0) return;
  const auto &in2(reinterpret_cast<const cfmav<Cmplx<T>>&>(in));
  const auto &out2(reinterpret_cast<const vfmav<Cmplx<T>>&>(out));
  const auto &kernel2(reinterpret_cast<const cmav<Cmplx<T>,1>&>(kernel));
  general_convolve_axis<pocketfft_c<T>, T>(in2, out2, axis, kernel2, nthreads,
    ExecConv1C());
  }

} // namespace detail_fft

} // namespace DUCC0_NAMESPACE

#endif // POCKETFFT_HDRONLY_H
