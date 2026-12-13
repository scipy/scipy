/*! \file ducc0/infra/mav.h
 *  Classes for dealing with multidimensional arrays
 *
 *  \copyright Copyright (C) 2019-2026 Max-Planck-Society
 *  \copyright Copyright (C) 2026 Philipp Arras
 *  \author Martin Reinecke
 *  \author Philipp Arras
 *  */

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

#ifndef DUCC0_MAV_H
#define DUCC0_MAV_H

#include <algorithm>
#include <array>
#include <vector>
#include <memory>
#include <numeric>
#include <cstddef>
#include <functional>
#include <iterator>
#include <limits>
#include <tuple>
#include <type_traits>
#include "ducc0/infra/cpp17_compat.h"
#include "ducc0/infra/useful_macros.h"
#include "ducc0/infra/type_concepts.h"
#include "ducc0/infra/error_handling.h"
#include "ducc0/infra/aligned_array.h"
#include "ducc0/infra/misc_utils.h"
#include "ducc0/infra/threading.h"

namespace DUCC0_NAMESPACE {

namespace detail_mav {

using namespace std;

struct uninitialized_dummy {};
inline constexpr uninitialized_dummy UNINITIALIZED;

static inline void page_in_memory2(char *ptr, size_t sz, size_t nthreads=1)
  {
  if (sz==0) return;
// FIXME: can we determine the real page size for the underlying chunk of memory?
  size_t pagesize = 4096;
  size_t npages = (sz+pagesize-1)/pagesize;
// FIXME: perhaps reduce nthreads if number of pages is low?
  nthreads = min(adjust_nthreads(nthreads), max(size_t(1), npages/1024));
  execParallel(npages, nthreads, [&](size_t lo, size_t hi) {
  for (size_t i=lo; i<hi; ++i)
    ptr[i*pagesize]=char(1);  // touch the memory page with a write access
    });
  }
template<typename T> void page_in_memory(T *ptr, size_t sz, size_t nthreads=1)
  { page_in_memory2(reinterpret_cast<char *>(ptr), sizeof(T)*sz, nthreads); }

struct PAGE_IN
  {
  size_t nthreads;
  explicit PAGE_IN(size_t nthreads_) : nthreads(nthreads_) {}
  };

template<typename T> class cmembuf
  {
  protected:
    // ptr.get() is the data pointer. Ownership is type-erased in the control
    // block (none for externally owned data), so any kind of memory fits.
    shared_ptr<T> ptr;

    cmembuf(const T *d_, const cmembuf &other)
      : ptr(other.ptr, const_cast<T *>(d_)) {}
    // takes ownership of a container with a data() member
    template<typename C> explicit cmembuf(shared_ptr<C> c)
      : ptr(c, c->data()) {}

    // externally owned data pointer
    explicit cmembuf(const T *d_)
      : cmembuf(d_, cmembuf()) {}
    // share another memory buffer, but read-only
    cmembuf(const cmembuf &other) = default;
    explicit cmembuf(size_t sz)
      : cmembuf(make_shared<vector<T>>(sz)) {}
    cmembuf(size_t sz, uninitialized_dummy)
      : cmembuf(make_shared<quick_array<T>>(sz))
      {
#if 0 // "poison" the array with a fixed value; use for debugging
      for (size_t i=0; i<sz; ++i) ptr.get()[i]=T(42000000);
#endif
      }
    cmembuf(size_t sz, PAGE_IN page_in)
      : cmembuf(sz, UNINITIALIZED)
      { page_in_memory(ptr.get(), sz, page_in.nthreads); }
    // take over another memory buffer
    cmembuf(cmembuf &&other) = default;

  public:
    cmembuf() {}
    void assign(const cmembuf &other)
      { ptr = other.ptr; }
    // read access to element #i
    template<DUCC0_INTEGRAL I> const T &raw(I i) const
      { return data()[i]; }
    // read access to data area
    const T *data() const
      { return ptr.get(); }

    // prefetch the specified element for reading
    template<DUCC0_INTEGRAL I> void prefetch_r(I i) const
      { DUCC0_PREFETCH_R(&data()[i]); }
    template<DUCC0_INTEGRAL I> void prefetch_w(I i) const
      { DUCC0_PREFETCH_W(&data()[i]); }
  };

inline constexpr size_t MAXIDX=numeric_limits<size_t>::max();

struct slice
  {
  size_t beg, end;
  ptrdiff_t step;
  slice() : beg(0), end(MAXIDX), step(1) {}
  slice(size_t idx) : beg(idx), end(idx), step(1) {}
  slice(size_t beg_, size_t end_, ptrdiff_t step_=1)
    : beg(beg_), end(end_), step(step_)
    {
    MR_assert(step!=0, "slice step must not be 0");
    // FIXME: support (MAXIDX,MAXIDX,-1) and similar? (reversal)
    if ((beg!=end) && (end!=MAXIDX))
      MR_assert((beg<end)!=(step<0), "step does not match begin, end ordering");
    }

  size_t size(size_t shp) const
    {
    if (beg==end) return 0;
    if (step>0) return (min(shp,end)-beg+step-1)/step;
    // negative step
    if (end==MAXIDX)
      return (beg-step)/(-step);
    return (beg-end-step-1)/(-step);
    }
  };

#ifndef DUCC0_CPP17_MODE
/// Optional initialization argument of the allocating array constructors:
/// UNINITIALIZED or PAGE_IN(nthreads). Without one, entries are value-initialized.
template<typename T> concept mav_init
  = same_as<T, uninitialized_dummy> || same_as<T, PAGE_IN>;
#endif

// C-contiguous strides for shape \a shp, written to \a str
template<size_t Extent> inline void shape2stride(span<const size_t, Extent> shp, span<ptrdiff_t, Extent> str)
  {
  ptrdiff_t stride=1;
  if constexpr (Extent==dynamic_extent)
    {
    MR_assert(shp.size()==str.size(), "dimensions mismatch");
    for (size_t i=shp.size(); i>0; --i)
      {
      str[i-1]=stride;
      stride*=ptrdiff_t(shp[i-1]);
      }
    }
  else
    for (size_t i=Extent; i>0; --i)
      {
      str[i-1]=stride;
      stride*=ptrdiff_t(shp[i-1]);
      }
  }

template<size_t N, size_t ...Is> DUCC0_ALWAYS_INLINE void shape2stride_impl(const array<size_t, N> &shp,
  array<ptrdiff_t, N> &str, index_sequence<Is...>)
  {
  [[maybe_unused]] ptrdiff_t stride=1;
  ((str[N-1-Is]=stride, stride*=ptrdiff_t(shp[N-1-Is])), ...);
  }
template<size_t N> inline void shape2stride(const array<size_t, N> &shp,
  array<ptrdiff_t, N> &str)
  { shape2stride_impl(shp, str, make_index_sequence<N>{}); }

// Number of entries of an array with shape \a shp
inline size_t shape_size(span<const size_t> shp)
  { return reduce(shp.begin(), shp.end(), size_t(1), multiplies<>()); }

template<size_t N, size_t ...Is> DUCC0_ALWAYS_INLINE size_t shape_size_impl(
  const array<size_t, N> &shp, index_sequence<Is...>)
  { return (size_t(1) * ... * shp[Is]); }
template<size_t N> inline size_t shape_size(const array<size_t, N> &shp)
  { return shape_size_impl(shp, make_index_sequence<N>{}); }

template<size_t Extent> inline bool is_contiguous(span<const size_t, Extent> shp, span<const ptrdiff_t, Extent> str)
  {
  ptrdiff_t stride=1;
  if constexpr (Extent==dynamic_extent)
    {
    MR_assert(shp.size()==str.size(), "dimensions mismatch");
    for (size_t i=shp.size(); i>0; --i)
      {
      if ((shp[i-1]!=1) && (str[i-1]!=stride)) return false;
      stride *= ptrdiff_t(shp[i-1]);
      }
    }
  else
    for (size_t i=Extent; i>0; --i)
      {
      if ((shp[i-1]!=1) && (str[i-1]!=stride)) return false;
      stride *= ptrdiff_t(shp[i-1]);
      }
  return true;
  }

// Offset of the entry at multi-index \a ns for strides \a str
template<DUCC0_INTEGRAL... Ns> inline ptrdiff_t strided_idx(
  [[maybe_unused]] span<const ptrdiff_t> str, Ns... ns)
  {
  ptrdiff_t res=0;
  [[maybe_unused]] size_t dim=0;
  ((res += str[dim++]*ptrdiff_t(ns)), ...);
  return res;
  }

// Strides after inserting the axes of (shp, str) at positions \a axpos of a
// higher-dimensional array; new axes get stride 0. \a new_str must be zeroed.
inline void extend_and_broadcast_info(span<const size_t> shp,
  span<const ptrdiff_t> str, span<const size_t> new_shape,
  span<const size_t> axpos, span<ptrdiff_t> new_str)
  {
  MR_assert(new_shape.size()>=shp.size(), "new shape smaller than original one");
  MR_assert(axpos.size()==shp.size(), "bad axpos size");
  MR_assert(new_str.size()==new_shape.size(), "bad stride size");
  for (size_t i=0; i<shp.size(); ++i)
    {
    MR_assert(axpos[i]<new_shape.size(), "bad axis number");
    MR_assert(shp[i]==new_shape[axpos[i]], "axis length mismatch");
    for (size_t j=0; j<i; ++j)
      MR_assert(axpos[j]!=axpos[i], "repeated axis position");
    new_str[axpos[i]] = str[i];
    }
  }

inline void transpose_info(span<const size_t> shp, span<const ptrdiff_t> str,
  span<const size_t> axes, span<size_t> shp2, span<ptrdiff_t> str2)
  {
  MR_assert(axes.size()==shp.size(), "bad axes length");
  for (size_t i=0; i<axes.size(); ++i)
    {
    MR_assert(axes[i]<shp.size(), "invalid axis number");
    for (size_t j=0; j<i; ++j)
      MR_assert(axes[j]!=axes[i], "repeated axis");
    shp2[i] = shp[axes[i]];
    str2[i] = str[axes[i]];
    }
  }

/// Number of dimensions that remain after applying \a slices
// To be replaced with ranges::count_if at some point
inline size_t subdata_ndim(span<const slice> slices)
  {
  size_t res=0;
  for (const auto &s: slices) if (s.beg!=s.end) ++res;
  return res;
  }

// Returns the offset; writes the output shape/stride (sized by the caller)
inline ptrdiff_t subdata_info(span<const size_t> shp, span<const ptrdiff_t> str,
  span<const slice> slices, span<size_t> nshp, span<ptrdiff_t> nstr)
  {
  MR_assert(slices.size()==shp.size(), "incorrect number of slices");
  MR_assert(nshp.size()==subdata_ndim(slices), "bad extent");
  MR_assert(nstr.size()==nshp.size(), "bad extent");
  ptrdiff_t nofs=0;
  for (size_t i=0, i2=0; i<shp.size(); ++i)
    {
    if (shp[i]==0)
      {
      MR_assert((slices[i].beg==0) && (slices[i].end==MAXIDX), "bad subset");
      nshp[i2]=0;
      nstr[i2]=0;
      ++i2;
      }
    else
      {
      MR_assert(slices[i].beg<shp[i], "bad subset");
      nofs+=slices[i].beg*str[i];
      if (slices[i].beg!=slices[i].end)
        {
        auto ext = slices[i].size(shp[i]);
        MR_assert(slices[i].beg+(ext-1)*slices[i].step<shp[i], "bad subset");
        nshp[i2]=ext; nstr[i2]=slices[i].step*str[i];
        ++i2;
        }
      }
    }
  return nofs;
  }

inline constexpr size_t dynamic_rank = dynamic_extent;

// Rank of a shape/stride container
template<typename C> struct rank_of_impl {};
template<typename T, typename A> struct rank_of_impl<vector<T, A>>
  { static constexpr size_t value = dynamic_rank; };
template<template<typename, size_t> typename Tc, typename T, size_t N>
  struct rank_of_impl<Tc<T, N>>
  { static constexpr size_t value = N; };
template<typename C> inline constexpr size_t rank_of = rank_of_impl<C>::value;

// Zero-filled shape/stride container with nd entries
template<typename C> C zeros(size_t nd)
  {
  if constexpr (rank_of<C> == dynamic_rank) return C(nd, 0);
  else
    {
    MR_assert(nd==rank_of<C>, "dimensionality mismatch");
    return C{};
    }
  }


/// Helper class containing shape and stride information of a `mav` object.
template<template<typename, size_t> typename Tcontainer, size_t R> class mav_info_proto
  {
  public:
    static constexpr bool dyn = (R==dynamic_rank);
    template<typename Arg> static constexpr size_t newR (Arg val) { return dyn ? R : val; }
    using shape_t  = conditional_t<dyn, vector<size_t>,    Tcontainer<size_t, R>   >;
    using stride_t = conditional_t<dyn, vector<ptrdiff_t>, Tcontainer<ptrdiff_t, R>>;

  protected:
    shape_t shp;
    stride_t str;
    size_t sz;

    static stride_t shape2stride(const shape_t &shp)
      {
      auto res = zeros<stride_t>(shp.size());
      detail_mav::shape2stride(span<const size_t, R>(shp), span<ptrdiff_t, R>(res));
      return res;
      }

  public:
    /// Constructs an object with all extents and strides set to zero
    /// (one-dimensional for dynamic rank).
    mav_info_proto()
      : shp(zeros<shape_t>(dyn ? 1 : R)), str(zeros<stride_t>(dyn ? 1 : R)), sz(0) {}
    /// Constructs an object with the given shape and stride.
    mav_info_proto(const shape_t &shape_, const stride_t &stride_)
      : shp(shape_), str(stride_), sz(shape_size(shp))
      { MR_assert(shp.size()==str.size(), "dimensions mismatch"); }
    /// Same, taking over the storage of \a shape_ and \a stride_.
    mav_info_proto(shape_t &&shape_, stride_t &&stride_) DUCC0_REQUIRES(dyn)
      : shp(std::move(shape_)), str(std::move(stride_)), sz(shape_size(shp))
      { MR_assert(shp.size()==str.size(), "dimensions mismatch"); }
    /// Constructs an object with the given shape and computes the strides
    /// automatically, assuming a C-contiguous memory layout.
    explicit mav_info_proto(const shape_t &shape_)
      : shp(shape_), str(shape2stride(shp)), sz(shape_size(shp)) {}
    /// Converts between fixed and dynamic rank: implicitly towards dynamic
    /// rank, explicitly (with a runtime check) towards fixed rank.
    template<template<typename, size_t> typename Tc2, size_t R2>
      DUCC0_REQUIRES (dyn || (R2==dynamic_rank))
    DUCC0_EXPLICIT(!dyn) mav_info_proto(const mav_info_proto<Tc2, R2> &other)
      : shp(zeros<shape_t>(other.ndim())), str(zeros<stride_t>(other.ndim())),
        sz(other.size())
      {
      copy(other.shape().begin(), other.shape().end(), shp.begin());
      copy(other.stride().begin(), other.stride().end(), str.begin());
      }
    void assign(const mav_info_proto &other)
      {
      shp = other.shp;
      str = other.str;
      sz = other.sz;
      }
    /// Returns the dimensionality of the object.
    size_t constexpr ndim() const { return shp.size(); }
    /// Returns the total number of entries in the object.
    size_t size() const { return sz; }
    /// Returns the shape of the object.
    const shape_t &shape() const { return shp; }
    /// Returns the length along dimension \a i.
    size_t shape(size_t i) const { return shp[i]; }
    /// Returns the strides of the object.
    const stride_t &stride() const { return str; }
    /// Returns the stride along dimension \a i.
    ptrdiff_t stride(size_t i) const { return str[i]; }
    /// Returns true iff the last dimension has stride 1.
    /**  Typically used for optimization purposes. */
    bool last_contiguous() const
      { return ((ndim()==0) || (str.back()==1)); }
    /** Returns true iff the object is C-contiguous, i.e. if the stride of the
     *  last dimension is 1, the stride for the next-to-last dimension is the
     *  shape of the last dimension etc. */
    bool contiguous() const
      { return is_contiguous(span<const size_t, R>(shp), span<const ptrdiff_t, R>(str)); }
    /// Returns true iff this->shape and \a other.shape match.
    bool conformable(const mav_info_proto &other) const
      { return shp==other.shp; }
    /// Returns true iff this->shape and \a other match.
    bool conformable(const shape_t &other) const
      { return shp==other; }
    /// Returns the one-dimensional index of an entry from the given
    /// multi-dimensional index tuple, taking strides into account.
    template<DUCC0_INTEGRAL... Ns> ptrdiff_t idx(Ns... ns) const
      {
      if constexpr (dyn)
        MR_assert(ndim()==sizeof...(ns), "incorrect number of indices");
      else
        static_assert(R==sizeof...(ns), "incorrect number of indices");
      return strided_idx(str, ns...);
      }
    ptrdiff_t idx(const shape_t &ns) const
      { return idxval(ns.begin(), ns.end()); }
    template<DUCC0_CONCEPT(random_access_iterator) RAiter> ptrdiff_t idxval(RAiter beg, RAiter end) const
      {
      MR_assert(ndim()==size_t(end-beg), "incorrect number of indices");
      ptrdiff_t res = 0;
      for (size_t i=0; i<ndim(); ++i, ++beg) res += str[i]* ptrdiff_t(*beg);
      return res;
      }
    /// Returns the common broadcast shape of *this and \a shp2
    shape_t bcast_shape(const shape_t &shp2) const DUCC0_REQUIRES(dyn)
      {
      shape_t res(max(shp.size(), shp2.size()), 1);
      for (size_t i=0; i<shp.size(); ++i)
        res[i+res.size()-shp.size()] = shp[i];
      for (size_t i=0; i<shp2.size(); ++i)
        {
        size_t i2 = i+res.size()-shp2.size();
        if (res[i2]==1)
          res[i2] = shp2[i];
        else
          MR_assert((res[i2]==shp2[i])||(shp2[i]==1),
            "arrays cannot be broadcast together");
        }
      return res;
      }
    void bcast_to_shape(const shape_t &shp2) DUCC0_REQUIRES(dyn)
      {
      MR_assert(shp2.size()>=shp.size(), "cannot reduce dimensionality");
      stride_t newstr(shp2.size(), 0);
      for (size_t i=0; i<shp.size(); ++i)
        {
        size_t i2 = i+shp2.size()-shp.size();
        if (shp[i]!=1)
          {
          MR_assert(shp[i]==shp2[i2], "arrays cannot be broadcast together");
          newstr[i2] = str[i];
          }
        }
      shp = shp2;
      str = newstr;
      sz = shape_size(shp);
      }

    void swap_axes(size_t ax0, size_t ax1)
      {
      MR_assert(ax0<ndim() && ax1<ndim(), "bad axes");
      if (ax0==ax1) return;
      swap(shp[ax0], shp[ax1]);
      swap(str[ax0], str[ax1]);
      }

    /// Inserts the axes of *this at positions \a axpos of \a new_shape;
    /// the other axes get stride 0. The result has the rank of \a new_shape.
    template<typename Tshp> [[nodiscard]] auto extend_and_broadcast
      (const Tshp &new_shape, const vector<size_t> &axpos) const
      {
      using res_t = mav_info_proto<Tcontainer, rank_of<Tshp>>;
      static_assert(dyn || res_t::dyn || (rank_of<Tshp> >= R),
        "new shape smaller than original one");
      auto new_stride = zeros<typename res_t::stride_t>(new_shape.size());
      extend_and_broadcast_info(shp, str, new_shape, axpos, new_stride);
      return res_t(new_shape, new_stride);
      }
    template<typename Tshp> [[nodiscard]] auto extend_and_broadcast
      (const Tshp &new_shape, size_t firstaxis) const
      {
      vector<size_t> axpos(ndim());
      std::iota(axpos.begin(), axpos.end(), firstaxis);
      return extend_and_broadcast(new_shape, axpos);
      }
    [[nodiscard]] mav_info_proto transpose(const shape_t &axes) const
      {
      auto shp2 = zeros<shape_t>(ndim());
      auto str2 = zeros<stride_t>(ndim());
      transpose_info(shp, str, axes, shp2, str2);
      return mav_info_proto(shp2, str2);
      }
    [[nodiscard]] auto prepend_1() const
      {
      using res_t = mav_info_proto<Tcontainer, newR(R+1)>;
      auto newshp = zeros<typename res_t::shape_t>(ndim()+1);
      auto newstr = zeros<typename res_t::stride_t>(ndim()+1);
      newshp[0] = 1;
      copy(shp.begin(), shp.end(), newshp.begin()+1);
      copy(str.begin(), str.end(), newstr.begin()+1);
      return res_t(newshp, newstr);
      }

  protected:
    // Info and offset of the sub-array described by \a slices; the result
    // has rank \a nd2.
    template<size_t nd2=dynamic_rank> auto subdata(span<const slice> slices) const
      {
      using res_t = mav_info_proto<Tcontainer, nd2>;
      auto nd = subdata_ndim(slices);
      auto nshp = zeros<typename res_t::shape_t>(nd);
      auto nstr = zeros<typename res_t::stride_t>(nd);
      auto nofs = subdata_info(shp, str, slices, nshp, nstr);
      return make_tuple(res_t(std::move(nshp), std::move(nstr)), nofs);
      }
  };

template<size_t R> using mav_info = mav_info_proto<std::array, R>;
/// Helper class containing shape and stride information of an `fmav` object
using fmav_info = mav_info<dynamic_rank>;

/// Read-only view of an array with \a R dimensions (or a runtime number of
/// dimensions if R==dynamic_rank, see cfmav). Memory is reference-counted,
/// unless it is externally owned.
template<typename T, size_t R> class cmav: public mav_info<R>, public cmembuf<T>
  {
  protected:
    template<typename T2, size_t R2> friend class cmav;
    template<typename T2, size_t R2> friend class vmav;

    using tinfo = mav_info<R>;
    using tbuf = cmembuf<T>;
    using tinfo::shp, tinfo::str, tinfo::dyn, tinfo::newR;

    // NOTE: assert_compactness is false for a fully reversed contiguous array.
    void assert_compactness() const
      {
      ptrdiff_t ofs=0;
      for (size_t i=0; i<ndim(); ++i)
        ofs += (ptrdiff_t(shp[i])-1)*str[i];
      MR_assert(ofs+1==ptrdiff_t(size()), "array is not compact");
      }

  public:
    using typename tinfo::shape_t;
    using typename tinfo::stride_t;
    using tbuf::raw, tbuf::data;
    using element_type = const T;
    using value_type = T;
    using tinfo::ndim, tinfo::contiguous, tinfo::size, tinfo::idx, tinfo::idxval,
          tinfo::conformable;

  protected:
    explicit cmav(const shape_t &shp_)
      : tinfo(shp_), tbuf(size()) {}
    cmav(const shape_t &shp_, uninitialized_dummy)
      : tinfo(shp_), tbuf(size(), UNINITIALIZED) {}
    cmav(const shape_t &shp_, PAGE_IN page_in)
      : tinfo(shp_), tbuf(size(), page_in) {}
    cmav(const shape_t &shp_, const stride_t &str_, uninitialized_dummy)
      : tinfo(shp_, str_), tbuf(size(), UNINITIALIZED)
      { assert_compactness(); }
    cmav(const shape_t &shp_, const stride_t &str_, PAGE_IN page_in)
      : tinfo(shp_, str_), tbuf(size(), page_in)
      { assert_compactness(); }
    cmav(const tinfo &info, const tbuf &buf)
      : tinfo(info), tbuf(buf) {}
    cmav(const tinfo &info, const T *d_, const tbuf &buf)
      : tinfo(info), tbuf(d_, buf) {}
    cmav(tinfo &&info, const T *d_, const tbuf &buf)
      : tinfo(std::move(info)), tbuf(d_, buf) {}

  public:
    cmav() {}
    cmav(const T *d_, const shape_t &shp_, const stride_t &str_)
      : tinfo(shp_, str_), tbuf(d_) {}
    cmav(const T *d_, const shape_t &shp_)
      : tinfo(shp_), tbuf(d_) {}
    cmav(const T *d_, const tinfo &info)
      : tinfo(info), tbuf(d_) {}
    /// Shares the memory of \a buf, with the given shape and strides.
    cmav(const tbuf &buf, const shape_t &shp_, const stride_t &str_)
      : tinfo(shp_, str_), tbuf(buf) {}
    /// Converts between fixed and dynamic rank: implicitly towards dynamic
    /// rank, explicitly (with a runtime check) towards fixed rank.
    template<size_t R2> DUCC0_REQUIRES ((R2!=R) && (dyn || (R2==dynamic_rank)))
    DUCC0_EXPLICIT(!dyn) cmav(const cmav<T, R2> &other)
      : tinfo(other), tbuf(other) {}

    // no-op. Needed for template tricks.
    cmav<T, dynamic_rank> to_fmav() const { return *this; }

    void assign(const cmav &other)
      {
      tinfo::assign(other);
      tbuf::assign(other);
      }

    /// Returns the data entry at the given set of indices.
    template<DUCC0_INTEGRAL... Ns> const T &operator()(Ns... ns) const
      { return raw(idx(ns...)); }
    const T &operator()(const shape_t &ns) const
      { return raw(idx(ns)); }
    template<DUCC0_CONCEPT(random_access_iterator) RAiter> const T& val(RAiter beg, RAiter end) const
      { return raw(idxval(beg, end)); }

    template<DUCC0_INTEGRAL... Ns> void prefetch_r(Ns... ns) const
      { tbuf::prefetch_r(idx(ns...)); }
    void prefetch_r(const shape_t &ns) const
      { tbuf::prefetch_r(idx(ns)); }

    /// View of the sub-array described by \a slices, with rank \a nd2.
    /// Meant for slice lists whose length is only known at runtime; if length
    /// is known at compile time, prefer sub().
    template<size_t nd2=dynamic_rank> cmav<T, nd2> subarray(const vector<slice> &slices) const
      {
      auto [ninfo, nofs] = tinfo::template subdata<nd2>(slices);
      return {std::move(ninfo), data()+nofs, *this};
      }
    /// View of a sub-array, in the style of std::submdspan: an integer
    /// selects one index and drops the axis, a slice keeps the axis
    /// (slice() keeps all of it). For fixed rank, the result rank is
    /// computed at compile time; for dynamic rank, it stays dynamic.
    template<typename... S> DUCC0_REQUIRES (((integral<S> || same_as<S, slice>) && ...)
      && (dyn || (sizeof...(S)==R)))
    auto sub(S... s) const
      {
      static_assert(dyn || (sizeof...(S)==R), "sub: bad argument set");
      constexpr size_t nd2 = newR((size_t(is_same_v<S,slice>) + ... + 0));
      const array<slice, sizeof...(S)> slc{slice(s)...};
      auto [ninfo, nofs] = tinfo::template subdata<nd2>(slc);
      return cmav<T, nd2>(std::move(ninfo), data()+nofs, *this);
      }
    /// The result has the rank of \a new_shape.
    template<typename Tshp> [[nodiscard]] cmav<T, rank_of<Tshp>> extend_and_broadcast
      (const Tshp &new_shape, const vector<size_t> &axpos) const
      { return {tinfo::extend_and_broadcast(new_shape, axpos), *this}; }
    template<typename Tshp> [[nodiscard]] cmav<T, rank_of<Tshp>> extend_and_broadcast
      (const Tshp &new_shape, size_t firstaxis) const
      { return {tinfo::extend_and_broadcast(new_shape, firstaxis), *this}; }

    static cmav build_uniform(const shape_t &shape, const T &value)
      {
      // one-element buffer, broadcast to the full shape via zero strides
      auto tshp = zeros<shape_t>(shape.size());
      fill(tshp.begin(), tshp.end(), 1);
      cmav tmp(tshp);
      const_cast<T &>(tmp.raw(0)) = value;
      return cmav(tmp, shape, zeros<stride_t>(shape.size()));
      }
    static cmav build_empty() DUCC0_REQUIRES (!dyn)
      { return cmav(static_cast<T *>(nullptr), shape_t{}); }
    [[nodiscard]] cmav transpose(const shape_t &axes) const
      { return cmav(tinfo::transpose(axes), *this); }
    [[nodiscard]] cmav<T, newR(R+1)> prepend_1() const
      { return {tinfo::prepend_1(), *this}; }
    template<size_t R2> cmav<T, R2> reinterpret
      (const typename cmav<T, R2>::shape_t &newshp,
       const typename cmav<T, R2>::stride_t &newstr) const
      { return cmav<T, R2>(*this, newshp, newstr); }
  };

/// Read-only view of an array with a runtime number of dimensions
template<typename T> using cfmav = cmav<T, dynamic_rank>;

/// Writable view of an array, see cmav.
template<typename T, size_t R> class vmav: public cmav<T, R>
  {
  protected:
    template<typename T2, size_t R2> friend class vmav;

    using parent = cmav<T, R>;
    using tinfo = mav_info<R>;
    using tbuf = cmembuf<T>;
    using tinfo::dyn, tinfo::newR, tinfo::idx, tinfo::idxval;

  public:
    using typename tinfo::shape_t;
    using tinfo::ndim;
    using typename tinfo::stride_t;
    using element_type = T;
    using value_type = T;

  protected:
    vmav(const tinfo &info, T *d_, const tbuf &buf)
      : parent(info, d_, buf) {}
    vmav(tinfo &&info, T *d_, const tbuf &buf)
      : parent(std::move(info), d_, buf) {}
    vmav(const tinfo &info, const tbuf &buf)
      : parent(info, buf) {}
    vmav(const tbuf &buf, const shape_t &shp_, const stride_t &str_)
      : parent(buf, shp_, str_) {}

  public:
    vmav() {}
    vmav(T *d_, const shape_t &shp_, const stride_t &str_)
      : parent(d_, shp_, str_) {}
    vmav(T *d_, const shape_t &shp_)
      : parent(d_, shp_) {}
    vmav(T *d_, const tinfo &info)
      : parent(d_, info) {}
    explicit vmav(const shape_t &shp_)
      : parent(shp_) {}
    vmav(const shape_t &shp_, uninitialized_dummy)
      : parent(shp_, UNINITIALIZED) {}
    vmav(const shape_t &shp_, PAGE_IN page_in)
      : parent(shp_, page_in) {}
    vmav(const shape_t &shp_, const stride_t &str_, uninitialized_dummy)
      : parent(shp_, str_, UNINITIALIZED) {}
    vmav(const shape_t &shp_, const stride_t &str_, PAGE_IN page_in)
      : parent(shp_, str_, page_in) {}
    /// Shares the data of \a other, with a new shape and strides.
    vmav(const vmav &other, const shape_t &shp_, const stride_t &str_)
      : parent(other, shp_, str_) {}
    /// Converts between fixed and dynamic rank: implicitly towards dynamic
    /// rank, explicitly (with a runtime check) towards fixed rank.
    template<size_t R2> DUCC0_REQUIRES ((R2!=R) && (dyn || (R2==dynamic_rank)))
    DUCC0_EXPLICIT(!dyn) vmav(const vmav<T, R2> &other)
      : parent(other) {}

    void assign(const vmav &other)
      { parent::assign(other); }
    void unassign()
      { assign(vmav()); }
    // Needed for template tricks.
    vmav<T, dynamic_rank> to_fmav() const { return *this; }

    template<DUCC0_INTEGRAL... Ns> T &operator()(Ns... ns) const
      { return raw(idx(ns...)); }
    T &operator()(const shape_t &ns) const
      { return raw(idx(ns)); }
    template<DUCC0_CONCEPT(random_access_iterator) RAiter> T &val(RAiter beg, RAiter end) const
      { return raw(idxval(beg, end)); }

    using parent::prefetch_r;
    template<DUCC0_INTEGRAL... Ns> void prefetch_w(Ns... ns) const
      { tbuf::prefetch_w(idx(ns...)); }
    void prefetch_w(const shape_t &ns) const
      { tbuf::prefetch_w(idx(ns)); }

    /// View of the sub-array described by \a slices, with rank \a nd2.
    template<size_t nd2=dynamic_rank> vmav<T, nd2> subarray(const vector<slice> &slices) const
      {
      auto [ninfo, nofs] = tinfo::template subdata<nd2>(slices);
      return {std::move(ninfo), data()+nofs, *this};
      }
    /// Writable counterpart of cmav::sub().
    template<typename... S> DUCC0_REQUIRES (((DUCC0_INTEGRAL<S> || same_as<S, slice>) && ...)
      && (dyn || (sizeof...(S)==R)))
    auto sub(S... s) const
      {
      static_assert(dyn || (sizeof...(S)==R), "sub: bad argument set");
      constexpr size_t nd2 = newR((size_t(is_same_v<S,slice>) + ... + 0));
      const array<slice, sizeof...(S)> slc{slice(s)...};
      auto [ninfo, nofs] = tinfo::template subdata<nd2>(slc);
      return vmav<T, nd2>(std::move(ninfo), data()+nofs, *this);
      }

    T *data() const
     { return tbuf::ptr.get(); }
    // read access to element #i
    template<DUCC0_INTEGRAL I> T &raw(I i) const
      { return data()[i]; }

    static vmav build_empty() DUCC0_REQUIRES (!dyn)
      { return vmav(static_cast<T *>(nullptr), shape_t{}); }

    /** Returns a writable array with the specified shape.
     *  The strides are chosen in such a way that critical strides (multiples
     *  of 4096 bytes) along any dimension are avoided, by enlarging the
     *  allocated memory slightly if necessary.
     *  \a init is forwarded to the constructor (e.g., UNINITIALIZED or
     *  PAGE_IN). Without it, the array data is default-initialized. */
    template<DUCC0_CONCEPT(mav_init)... Tinit>
    static vmav build_noncritical(const shape_t &shape, Tinit... init)
      {
      auto shape2 = noncritical_shape(shape, sizeof(T));
      vmav tmp(shape2, init...);
      if (shape2==shape) return tmp;
      vector<slice> slc(shape.size());
      for (size_t i=0; i<shape.size(); ++i) slc[i] = slice(0, shape[i]);
      return tmp.template subarray<R>(slc);
      }
    // extend_and_broadcast() is inherited from cmav: the result is read-only,
    // since broadcast axes (stride 0) let many indices share one entry.
    [[nodiscard]] vmav transpose(const shape_t &axes) const
      { return vmav(tinfo::transpose(axes), *this); }
    [[nodiscard]] vmav<T, newR(R+1)> prepend_1() const
      { return {tinfo::prepend_1(), *this}; }
    template<size_t R2> vmav<T, R2> reinterpret
      (const typename vmav<T, R2>::shape_t &newshp,
       const typename vmav<T, R2>::stride_t &newstr) const
      { return vmav<T, R2>(*this, newshp, newstr); }
  };

/// Writable view of an array with a runtime number of dimensions
template<typename T> using vfmav = vmav<T, dynamic_rank>;

// various operations involving fmav objects of the same shape -- experimental

DUCC0_NOINLINE tuple<fmav_info::shape_t, vector<fmav_info::stride_t>, size_t, size_t>
  multiprep(const vector<fmav_info> &info, const vector<size_t> &tsizes);
DUCC0_NOINLINE tuple<fmav_info::shape_t, vector<fmav_info::stride_t>>
  multiprep(const vector<fmav_info> &info);

template<typename... Ts, typename Func>
inline auto tuple_transform(tuple<Ts...> const& inputs, Func &&func)
  {
  return apply([&](auto &&... a)
    { return tuple<invoke_result_t<Func, Ts>...>{func(a)...}; }, inputs);
  }

template<typename Ttuple, typename Func>
inline void tuple_for_each(Ttuple &tpl, Func &&func)
  { apply([&](auto &... a){ (func(a), ...); }, tpl); }

template<typename Ttuple, typename Func>
inline void tuple_for_each_idx(Ttuple &tpl, Func &&func)
  { apply([&](auto &... a){ size_t i=0; (func(a, i++), ...); }, tpl); }

template<typename Ttuple> inline auto to_ref (const Ttuple &tuple)
  { return tuple_transform(tuple, [](auto &&ptr) -> auto & { return *ptr; }); }


template<typename Ttuple> inline void advance_contiguous (Ttuple &ptrs)
  { tuple_for_each(ptrs, [](auto &&ptr) { ++ptr; }); }
template<typename Ttuple, size_t N> inline void advance (Ttuple &ptrs,
  const array<ptrdiff_t, N> &str)
  {
  tuple_for_each_idx(ptrs, [&str](auto &&ptr, size_t idx)
                     { ptr += str[idx]; });
  }
template<typename Ttuple> inline void advance_by_n (Ttuple &ptrs,
  const vector<vector<ptrdiff_t>> &str, size_t idim, size_t n)
  {
  tuple_for_each_idx(ptrs, [idim,n,&str](auto &&ptr, size_t idx)
                     { ptr += n*str[idx][idim]; });
  }
template<typename Ttuple> inline Ttuple update_pointers (Ttuple ptrs,
  const vector<vector<ptrdiff_t>> &str, size_t idim, size_t i)
  {
  advance_by_n(ptrs, str, idim, i);
  return ptrs;
  }

template<typename Ttuple> inline auto get_strides
  (const vector<vector<ptrdiff_t>> &str, size_t idim)
  {
  array<ptrdiff_t, tuple_size_v<Ttuple>> res;
  for (size_t i=0; i<res.size(); ++i)
    res[i] = str[i][idim];
  return res;
  }

// Multithreaded mav_apply (and its variants) distribute the work along axis 0
// by default. If axis 0 is too short for a balanced static distribution among
// the threads, the combined index range of as many leading axes as necessary is
// distributed instead (definitely excluding blocks). The busiest thread is at
// most a factor of (BALANCE_FACTOR+1)/BALANCE_FACTOR slower than a perfectly
// balanced distribution (12.5% for the value 8). Larger values balance better,
// but split the work into shorter pieces increasing per-piece overhead.
inline constexpr size_t BALANCE_FACTOR=8;
inline size_t parallel_naxes(const vector<size_t> &shp, size_t nthreads,
  size_t block0)
  {
  size_t nmax = shp.size() - ((block0!=0) ? 1 : 0);
  size_t naxes=1, nwork=shp[0];
  while ((naxes<nmax) && (nwork<BALANCE_FACTOR*nthreads))
    nwork *= shp[naxes++];
  return naxes;
  }
inline size_t leading_size(const vector<size_t> &shp, size_t naxes)
  {
  size_t res=1;
  for (size_t i=0; i<naxes; ++i)
    res *= shp[i];
  return res;
  }
// Counterpart to parallel_naxes(). Calls func() for all parts of the iteration
// space that belong to the work items [lo; hi) of the index range that has been
// combined by parallel_naxes.
template<typename Ttuple, typename Func>
  inline void for_each_work_chunk(const vector<size_t> &shp,
    const vector<vector<ptrdiff_t>> &str, const Ttuple &ptrs, size_t naxes,
    size_t lo, size_t hi, Func &&func)
  {
  size_t idim = naxes-1;
  auto locshp(shp);
  vector<size_t> pos(naxes);
  while (lo<hi)
    {
    auto locptrs(ptrs);
    for (size_t i=naxes, rest=lo; i>0; --i)
      {
      pos[i-1] = rest%shp[i-1];
      rest /= shp[i-1];
      advance_by_n(locptrs, str, i-1, pos[i-1]);
      }
    size_t n=min(hi-lo, shp[idim]-pos[idim]);
    locshp[idim] = n;
    func(idim, locshp, locptrs);
    lo += n;
    }
  }

struct NoReduction { void reduceWith(NoReduction) {} };

template<typename ReduceType, typename Ttuple, typename Func>
  DUCC0_NOINLINE ReduceType applyReduceHelper_block(size_t idim,
    const vector<size_t> &shp, const vector<vector<ptrdiff_t>> &str,
    size_t bsi, size_t bsj, const Ttuple &ptrs, Func &&func)
  {
  ReduceType rt;
  auto leni=shp[idim], lenj=shp[idim+1];
  size_t nbi = (leni+bsi-1)/bsi;
  size_t nbj = (lenj+bsj-1)/bsj;
  const auto stri = get_strides<Ttuple>(str, idim),
             strj = get_strides<Ttuple>(str, idim+1);
  for (size_t bi=0; bi<nbi; ++bi)
    for (size_t bj=0; bj<nbj; ++bj)
      {
      auto locptrs(ptrs);
      advance_by_n(locptrs, str, idim, bi*bsi);
      advance_by_n(locptrs, str, idim+1, bj*bsj);
      for (size_t i=bi*bsi; i<min(leni, (bi+1)*bsi); ++i, advance(locptrs, stri))
        {
        auto locptrs2(locptrs);
        for (size_t j=bj*bsj; j<min(lenj, (bj+1)*bsj); ++j, advance(locptrs2, strj))
          rt.reduceWith(apply(func, to_ref(locptrs2)));
        }
      }
  return rt;
  }
template<typename ReduceType, typename Ttuple, typename Func>
  inline ReduceType applyReduceHelper_leaf(size_t idim, size_t len,
    const vector<vector<ptrdiff_t>> &str, const Ttuple &ptrs, Func &&func,
    bool last_contiguous)
  {
  ReduceType rt;
  auto locptrs(ptrs);
  if (last_contiguous)
    for (size_t i=0; i<len; ++i, advance_contiguous(locptrs))
      rt.reduceWith(apply(func, to_ref(locptrs)));
  else
    {
    const auto locstr = get_strides<Ttuple>(str, idim);
    for (size_t i=0; i<len; ++i, advance(locptrs, locstr))
      rt.reduceWith(apply(func, to_ref(locptrs)));
    }
  return rt;
  }
template<typename ReduceType, typename Ttuple, typename Func>
  DUCC0_NOINLINE ReduceType applyReduceHelper(size_t idim, const vector<size_t> &shp,
    const vector<vector<ptrdiff_t>> &str, size_t block0, size_t block1,
    const Ttuple &ptrs, Func &&func, bool last_contiguous)
  {
  auto len = shp[idim];
  ReduceType rt;
  if ((idim+2==shp.size()) && (block0!=0))  // we should do blocking
    rt.reduceWith(applyReduceHelper_block<ReduceType>(idim, shp, str,
      block0, block1, ptrs, func));
  else if (idim+2==shp.size())  // avoid a function call for every short row
    {
    auto locptrs(ptrs);
    const auto locstr = get_strides<Ttuple>(str, idim);
    for (size_t i=0; i<len; ++i, advance(locptrs, locstr))
      rt.reduceWith(applyReduceHelper_leaf<ReduceType>(idim+1, shp[idim+1],
        str, locptrs, func, last_contiguous));
    }
  else if (idim+1<shp.size())
    for (size_t i=0; i<len; ++i)
      rt.reduceWith(applyReduceHelper<ReduceType>(idim+1, shp, str, block0,
        block1, update_pointers(ptrs, str, idim, i), func, last_contiguous));
  else
    return applyReduceHelper_leaf<ReduceType>(idim, len, str, ptrs, func,
      last_contiguous);
  return rt;
  }
template<typename ReduceType, typename Func, typename Ttuple>
  inline ReduceType applyReduceHelper(const vector<size_t> &shp,
    const vector<vector<ptrdiff_t>> &str, size_t block0, size_t block1,
    const Ttuple &ptrs, Func &&func, size_t nthreads, bool last_contiguous)
  {
  ReduceType rt;
  if (shp.size()==0)
    rt.reduceWith(apply(std::forward<Func>(func), to_ref(ptrs)));
  else if (nthreads==1)
    rt.reduceWith(applyReduceHelper<ReduceType>(0, shp, str, block0, block1,
      ptrs, std::forward<Func>(func), last_contiguous));
  else
    {
    Mutex mut;
    size_t naxes = parallel_naxes(shp, adjust_nthreads(nthreads), block0);
    execParallel(leading_size(shp, naxes), nthreads, [&](size_t lo, size_t hi)
      {
      ReduceType local_rt;
      for_each_work_chunk(shp, str, ptrs, naxes, lo, hi,
        [&](size_t idim, const vector<size_t> &locshp, const Ttuple &locptrs)
        {
        local_rt.reduceWith(applyReduceHelper<ReduceType>(idim, locshp, str,
          block0, block1, locptrs, func, last_contiguous));
        });
      if constexpr (!is_same_v<ReduceType, NoReduction>)  // when not reducing, we don't need this
        {
        LockGuard lock(mut);
        rt.reduceWith(local_rt);
        }
      });
    }
  return rt;
  }

template<typename ReduceType, typename Func, typename... Targs>
  ReduceType mav_apply_reduce(Func &&func, size_t nthreads, const Targs &... args)
  {
  vector<fmav_info> infos;  // not from {args...}: that would copy all infos
  infos.reserve(sizeof...(args));
  (infos.emplace_back(args), ...);
  auto [shp, str, block0, block1] = multiprep(infos,
    {sizeof(typename Targs::value_type)...});
  bool last_contiguous = true;
  if (shp.size()>0)
    for (const auto &s:str)
      last_contiguous &= (s.back()==1);

  return applyReduceHelper<ReduceType>(shp, str, block0, block1,
    make_tuple(args.data()...), std::forward<Func>(func), nthreads,
    last_contiguous);
  }

template<typename Func, typename... Targs>
  void mav_apply(Func &&func, size_t nthreads, const Targs &... args)
  {
  mav_apply_reduce<NoReduction>([&func](auto &... refs)
    { func(refs...); return NoReduction(); }, nthreads, args...);
  }


template<typename T, size_t ndim> class mavref
  {
  private:
    const mav_info<ndim> &info;
    T *d;

  public:
    using shape_t = typename mav_info<ndim>::shape_t;
    using stride_t = typename mav_info<ndim>::stride_t;
    using element_type = T;
    using value_type = remove_cv_t<T>;
    mavref(const mav_info<ndim> &info_, T *d_) : info(info_), d(d_) {}
    template<DUCC0_INTEGRAL... Ns> T &operator()(Ns... ns) const
      { return d[info.idx(ns...)]; }
    /// Returns the total number of entries in the object.
    size_t size() const { return info.size(); }
    /// Returns the shape of the object.
    const shape_t &shape() const { return info.shape(); }
    /// Returns the length along dimension \a i.
    size_t shape(size_t i) const { return info.shape(i); }
    /// Returns the strides of the object.
    const stride_t &stride() const { return info.stride(); }
    /// Returns the stride along dimension \a i.
    ptrdiff_t stride(size_t i) const { return info.stride(i); }
    /// Returns true iff the last dimension has stride 1.
    /**  Typically used for optimization purposes. */
    bool last_contiguous() const
      { return info.last_contiguous(); }
    /** Returns true iff the object is C-contiguous, i.e. if the stride of the
     *  last dimension is 1, the stride for the next-to-last dimension is the
     *  shape of the last dimension etc. */
    bool contiguous() const
      { return info.contiguous(); }
    /// Returns true iff this->shape and \a other.shape match.
    bool conformable(const mavref &other) const
      { return shape()==other.shape(); }
  };

template<typename T, size_t ndim>
  mavref<T, ndim> make_mavref(const mav_info<ndim> &info_, T *d_)
  { return mavref<T, ndim>(info_, d_); }

template<typename Tptrs, typename Tinfos, size_t... Is>
  auto make_mavrefs(const Tptrs &ptrs, const Tinfos &infos, index_sequence<Is...>)
  { return make_tuple(make_mavref(get<Is>(infos), get<Is>(ptrs))...); }
template<typename Tptrs, typename Tinfos>
  auto make_mavrefs(const Tptrs &ptrs, const Tinfos &infos)
  { return make_mavrefs(ptrs, infos, make_index_sequence<tuple_size_v<Tptrs>>()); }

template<size_t ndim> auto make_infos(const fmav_info &info)
  {
  if constexpr(ndim>0)
    MR_assert(ndim<=info.ndim(), "bad dimensionality");
  auto iterdim = info.ndim()-ndim;
  fmav_info fout({info.shape().begin(),info.shape().begin()+iterdim},
                 {info.stride().begin(),info.stride().begin()+iterdim});

  typename mav_info<ndim>::shape_t shp;
  typename mav_info<ndim>::stride_t str;
  if constexpr (ndim>0)  // just to silence compiler warnings
    for (size_t i=0; i<ndim; ++i)
      {
      shp[i] = info.shape(iterdim+i);
      str[i] = info.stride(iterdim+i);
      }
  mav_info<ndim> iout(shp, str);
  return make_tuple(fout, iout);
  }

template<typename Tptrs, typename Tinfos, typename Func>
  DUCC0_NOINLINE void flexible_mav_applyHelper(size_t idim, const vector<size_t> &shp,
    const vector<vector<ptrdiff_t>> &str, const Tptrs &ptrs,
    const Tinfos &infos, Func &&func)
  {
  auto len = shp[idim];
  auto locptrs(ptrs);
  const auto locstr = get_strides<Tptrs>(str, idim);
  if (idim+1<shp.size())
    for (size_t i=0; i<len; ++i, advance(locptrs, locstr))
      flexible_mav_applyHelper(idim+1, shp, str, locptrs, infos, func);
  else
    for (size_t i=0; i<len; ++i, advance(locptrs, locstr))
      apply(func, make_mavrefs(locptrs, infos));
  }
template<typename Tptrs, typename Tinfos, typename Func>
  DUCC0_NOINLINE void flexible_mav_applyHelper(const vector<size_t> &shp,
    const vector<vector<ptrdiff_t>> &str, const Tptrs &ptrs,
    const Tinfos &infos, Func &&func, size_t nthreads)
  {
  if (shp.size()==0)
    apply(func, make_mavrefs(ptrs, infos));
  else if (nthreads==1)
    flexible_mav_applyHelper(0, shp, str, ptrs, infos, std::forward<Func>(func));
  else
    {
    size_t naxes = parallel_naxes(shp, adjust_nthreads(nthreads), 0);
    execParallel(leading_size(shp, naxes), nthreads, [&](size_t lo, size_t hi)
      {
      for_each_work_chunk(shp, str, ptrs, naxes, lo, hi,
        [&](size_t idim, const vector<size_t> &locshp, const Tptrs &locptrs)
        { flexible_mav_applyHelper(idim, locshp, str, locptrs, infos, func); });
      });
    }
  }

template<size_t... nds, typename Func, typename... Targs>
  void flexible_mav_apply(Func &&func, size_t nthreads, const Targs &... args)
  {
  static_assert(sizeof...(nds)==sizeof...(Targs),
    "need exactly one dimensionality per array argument");
  auto fullinfos = make_tuple(make_infos<nds>(fmav_info(args))...);
  auto [shp, str] = apply([](const auto &... fi)
    { return multiprep({get<0>(fi)...}); }, fullinfos);
  auto infos = tuple_transform(fullinfos, [](const auto &fi)
    { return get<1>(fi); });
  flexible_mav_applyHelper(shp, str, make_tuple(args.data()...), infos,
    std::forward<Func>(func), nthreads);
  }

}

using detail_mav::UNINITIALIZED;
using detail_mav::PAGE_IN;
using detail_mav::page_in_memory;
using detail_mav::fmav_info;
using detail_mav::mav_info;
using detail_mav::dynamic_rank;
using detail_mav::slice;
using detail_mav::MAXIDX;
using detail_mav::cfmav;
using detail_mav::vfmav;
using detail_mav::cmav;
using detail_mav::vmav;
using detail_mav::mav_apply;
using detail_mav::mav_apply_reduce;
using detail_mav::flexible_mav_apply;
}

#endif
