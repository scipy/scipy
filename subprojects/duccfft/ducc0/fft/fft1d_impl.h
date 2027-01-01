/*
This file is part of the ducc FFT library

Copyright (C) 2010-2026 Max-Planck-Society
Copyright (C) 2019 Peter Bell
Copyright (C) 2026 Philipp Arras

For the odd-sized DCT-IV transforms:
  Copyright (C) 2003, 2007-14 Matteo Frigo
  Copyright (C) 2003, 2007-14 Massachusetts Institute of Technology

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

#ifndef DUCC0_FFT1D_IMPL_H
#define DUCC0_FFT1D_IMPL_H

#include <cmath>
#include <memory>
#include <array>
#include <cstddef>
#include <algorithm>
#include <type_traits>
#include <utility>
#include <vector>
#include <typeindex>
#include "ducc0/infra/cpp17_compat.h"
#include "ducc0/infra/useful_macros.h"
#include "ducc0/infra/misc_utils.h"
#include "ducc0/math/cmplx.h"
#include "ducc0/infra/error_handling.h"
#include "ducc0/infra/aligned_array.h"
#include "ducc0/infra/simd.h"
#include "ducc0/infra/threading.h"
#include "ducc0/infra/system.h"
#include "ducc0/math/unity_roots.h"
#include "ducc0/fft/fft.h"

namespace DUCC0_NAMESPACE {

namespace detail_fft {

using namespace std;

namespace {

// Check for gcc versions affected by
// https://gcc.gnu.org/bugzilla/show_bug.cgi?id=124138
// which breaks double precision real-valued transforms with AVX512.
// If detected, switch maximum double precision FFT vector length to 4.
#if defined(__GNUC__) && !defined(__clang__) && \
  ((__GNUC__<13) || \
   ((__GNUC__==13) && (__GNUC_MINOR__<5)) || \
   ((__GNUC__==14) && (__GNUC_MINOR__<4)) || \
   ((__GNUC__==15) && (__GNUC_MINOR__<3)))
template<typename T> constexpr inline size_t fft1d_max_simdlen
  = (sizeof(T)<8) ? native_simd<T>::size() : ((native_simd<T>::size()<=4) ? native_simd<T>::size() : 4);
#else
template<typename T> constexpr inline size_t fft1d_max_simdlen
  = native_simd<T>::size();
#endif

/* whether SIMD types with v lanes are used for whole transforms (several in
   the lanes, or one in cfftp_soa): 2 lanes only if there is no wider SIMD
   type, since scalar data are faster otherwise, as the passes vectorize them
   with the full width (up to 2.5x for float) */
template<size_t v, typename T> constexpr inline bool use_simdlen
  = (v>=2) && ((v>=4) || (v==fft1d_max_simdlen<T>)) && simd_exists<T,v>;

// s with prefix in front of each of its lines
inline string prefix_lines(const string &s, const string &prefix)
  {
  string res = prefix;
  for (char c: s) { res += c; if (c=='\n') res += prefix; }
  return res;
  }
/* describe() text of a plan with sub-plans: "head{8 8 dft11}" if all sub-plans
   are single passes (no blank, brace or line break), otherwise head and
   below it each sub-plan as a block of lines, indented by two blanks */
inline string describe_tree(const string &head, const vector<string> &subs)
  {
  if (all_of(subs.begin(), subs.end(), [](const string &s)
    { return s.find_first_of(" {\n")==string::npos; }))
    {
    string res = head+"{";
    for (size_t i=0; i<subs.size(); ++i) res += (i ? " " : "")+subs[i];
    return res+"}";
    }
  string res = head;
  for (const auto &s: subs) res += "\n"+prefix_lines(s, "  ");
  return res;
  }
template<typename P> string describe_passes(const string &head, const vector<P> &passes)
  {
  vector<string> subs;
  for (const auto &p: passes) subs.push_back(p->describe());
  return describe_tree(head, subs);
  }

template <typename Tfs> class cfftp1: public cfftpass<Tfs>
  {
  private:
    virtual void *vexec(const type_index & /*ti*/, void * in, void * /*copy*/,
      void * /*buf*/, bool /*fwd*/, size_t /*nthreads*/) const
      { return in; }

  public:
    cfftp1() {}
    virtual size_t bufsize() const { return 0; }
    virtual bool needs_copy() const { return false; }
    virtual size_t footprint() const { return 0; }
    virtual string describe() const { return "1"; }
  };

// ---------------------------------------------------------------------------
// Compile-time generated radix codelets and the SoA single-transform driver
// ---------------------------------------------------------------------------

/* GCC 14.2 (manylinux_2_28 image, compiler of the official wheels) crashes
   on some static_for lambdas with -Wall -Wextra ("internal compiler error:
   in cxx_eval_indirect_ref"); for it, the code avoids them. */
#if defined(__GNUC__) && !defined(__clang__) && (__GNUC__==14) && (__GNUC_MINOR__==2)
#define DUCC0_GCC142_ICE 1
#else
#define DUCC0_GCC142_ICE 0
#endif

/* For a loop over n items: calls f(V(), m) with the SIMD type V of the widest
   width v (>=2) that is <= n, and returns m. f runs vectors over the items
   below m, the last one overlapping if m%v!=0 (an out-of-place loop computes
   those twice). m is n, unless at most tail items would remain after the last
   full vector: these the caller does as scalars, as all n if there is no such
   width (m=0). */
template<typename Tfs, size_t tail, typename F> DUCC0_ALWAYS_INLINE size_t with_simd_upto(size_t n, F &&f)
  {
  size_t m=0;
#ifdef DUCC0_COMPACT_FFT
  static_for<1>([&](auto s) DUCC0_LAMBDA_INLINE
#else
  static_for<4>([&](auto s) DUCC0_LAMBDA_INLINE
#endif
    {
    constexpr size_t v = fft1d_max_simdlen<Tfs> >> decltype(s)::value;
    if constexpr ((v>=2) && simd_exists<Tfs,v>)
      if ((m==0) && (v<=n))
        {
        m = ((tail>0) && (n%v<=tail)) ? n-n%v : n;
        f(typename simd_select<Tfs,v>::type(), m);
        }
    });
  return m;
  }
// calls f(integral_constant<size_t,V>()) for the V of Vs that equals v; false if none does
template<size_t... Vs, typename F> DUCC0_ALWAYS_INLINE bool with_value(size_t v, F &&f)
  { return (((v==Vs) && (f(integral_constant<size_t,Vs>()), true)) || ...); }

/* The virtual exec() of a pass class D (CRTP): calls D::exec_<fwd>() with the
   pointers cast to the data type that ti names, the scalar type or the SIMD
   type of one of the widths fft1d_max_simdlen<Tfs>>>s (W wraps them: Cmplx for
   the complex passes). D declares this class a friend. */
template<typename D, typename Tfs, typename Base, template<typename> class W> class pass_impl: public Base
  {
  private:
    template<typename T> void *call(void *in, void *copy, void *buf, bool fwd, size_t nthreads) const
      {
      const D &self = static_cast<const D &>(*this);
      auto in1 = static_cast<T *>(in), copy1 = static_cast<T *>(copy), buf1 = static_cast<T *>(buf);
      return fwd ? self.template exec_<true>(in1, copy1, buf1, nthreads)
                 : self.template exec_<false>(in1, copy1, buf1, nthreads);
      }
#if DUCC0_GCC142_ICE  // a static_for lambda in exec() crashes GCC 14.2
    template<size_t s> void *exec_simd(const type_index &ti, void *in, void *copy, void *buf,
      bool fwd, size_t nthreads) const
      {
#ifdef DUCC0_COMPACT_FFT
      constexpr size_t v = (s==0) ? fft1d_max_simdlen<Tfs> : 1;  // only the full SIMD width
#else
      constexpr size_t v = fft1d_max_simdlen<Tfs> >> s;
#endif
      if constexpr (v>1)
        {
        if constexpr (use_simdlen<v,Tfs>)
          {
          using T = W<typename simd_select<Tfs,v>::type>;
          static const auto tiv = tidx<T *>();
          if (ti==tiv) return call<T>(in, copy, buf, fwd, nthreads);
          }
        return exec_simd<s+1>(ti, in, copy, buf, fwd, nthreads);
        }
      else
        MR_fail("impossible vector length requested");
      }
#endif

    virtual void *vexec(const type_index &ti, void *in, void *copy, void *buf,
      bool fwd, size_t nthreads) const
      {
      static const auto tis = tidx<W<Tfs> *>();
      if (ti==tis) return call<W<Tfs>>(in, copy, buf, fwd, nthreads);
#if DUCC0_GCC142_ICE
      return exec_simd<0>(ti, in, copy, buf, fwd, nthreads);
#else
      void *res = nullptr;
#ifdef DUCC0_COMPACT_FFT
      static_for<1>([&](auto s) DUCC0_LAMBDA_INLINE
#else
      static_for<4>([&](auto s) DUCC0_LAMBDA_INLINE
#endif
        {
        constexpr size_t v = fft1d_max_simdlen<Tfs> >> decltype(s)::value;
        if constexpr (use_simdlen<v,Tfs>)
          {
          using T = W<typename simd_select<Tfs,v>::type>;
          static const auto tiv = tidx<T *>();
          if ((!res) && (ti==tiv)) res = call<T>(in, copy, buf, fwd, nthreads);
          }
        });
      MR_assert(res, "impossible vector length requested");
      return res;
#endif
      }
  };
template<typename D, typename Tfs> using cfftpass_impl = pass_impl<D, Tfs, cfftpass<Tfs>, Cmplx>;
template<typename D, typename Tfs> using rfftpass_impl = pass_impl<D, Tfs, rfftpass<Tfs>, type_identity_t>;

struct ct_cs { long double c, s; };
/* cos and sin of 2*pi*num/den, evaluated at compile time: tables for the odd
   radices, Taylor series for the twiddles inside the codelets of composite
   length (den = 6, 12, 16, 24, 32). long double may be just double (e.g. on
   arm64 macOS), so the angle is reduced exactly, in integers, to the nearest
   quarter turn q. The series of the rest (|x|<=pi/4) are evaluated by Horner's
   scheme, starting at the highest power. There is no cancellation: c and s lie
   in (-0.31,0], and each step multiplies the rounding error of 1+c or 1+s by
   less than 0.31. In double, the result is at most 0.72 ulp off for these den
   (but up to 2.6 ulp for other den<=200). */
DUCC0_CONSTEVAL ct_cs ct_sincos(size_t num, size_t den)
  {
  num %= den;
  // hardcoded, maximum accuracy values for common cases
  constexpr long double hsqrt2=0.5L*1.414213562373095048801688724209698L;
  auto xnum = (2*num>den) ? den-num : num; // mirror to first half if necessary
  auto sfct = (2*num>den) ? -1.L : 1.L; // if mirrored, negate the sine value
  if (num==0)       return { 1.L, 0.L};
  if ( 2*num ==  den) return {-1.L, 0.L};
  if ( 4*xnum==  den) return { 0.L, 1.L*sfct};
  if ( 8*xnum==  den) return { hsqrt2, hsqrt2*sfct};
  if ( 8*xnum==3*den) return {-hsqrt2, hsqrt2*sfct};
  if ( 3*xnum==  den) return {-.5L, 0.8660254037844386467637231707529362L*sfct};
  if ( 5*xnum==  den) return { 0.3090169943749474241022934171828191L, 0.9510565162951535721164393333793821L*sfct};
  if ( 5*xnum==2*den) return {-0.8090169943749474241022934171828191L, 0.5877852522924731291687059546390728L*sfct};
  if ( 7*xnum==  den) return { 0.6234898018587335305250048840042398L, 0.7818314824680298087084445266740578L*sfct};
  if ( 7*xnum==2*den) return {-0.2225209339563144042889025644967948L, 0.9749279121818236070181316829939312L*sfct};
  if ( 7*xnum==3*den) return {-0.9009688679024191262361023195074451L, 0.4338837391175581204757683328483588L*sfct};
  if ( 9*xnum==  den) return { 0.7660444431189780352023926505554167L, 0.6427876096865393263226434099072634L*sfct};
  if ( 9*xnum==2*den) return { 0.1736481776669303488517166267693148L, 0.9848077530122080593667430245895230L*sfct};
  if ( 9*xnum==4*den) return {-0.9396926207859083840541092773247315L, 0.3420201433256687330440996146822596L*sfct};
  if (11*xnum==  den) return { 0.8412535328311811688618116489193677L, 0.5406408174555975821076359543186917L*sfct};
  if (11*xnum==2*den) return { 0.4154150130018864255292741492296232L, 0.9096319953545183714117153830790285L*sfct};
  if (11*xnum==3*den) return {-0.1423148382732851404437926686163697L, 0.9898214418809327323760920377767188L*sfct};
  if (11*xnum==4*den) return {-0.6548607339452850640569250724662936L, 0.7557495743542582837740358439723444L*sfct};
  if (11*xnum==5*den) return {-0.9594929736144973898903680570663277L, 0.2817325568414296977114179153466169L*sfct};
  if (13*xnum==  den) return { 0.8854560256532098959003755220150989L, 0.4647231720437685456560153351331048L*sfct};
  if (13*xnum==2*den) return { 0.5680647467311558025118075591275166L, 0.8229838658936563945796174234393820L*sfct};
  if (13*xnum==3*den) return { 0.1205366802553230533490676874525436L, 0.9927088740980539928007516494925202L*sfct};
  if (13*xnum==4*den) return {-0.3546048870425356259696378926000185L, 0.9350162426854148234397845998378307L*sfct};
  if (13*xnum==5*den) return {-0.7485107481711010986346305997013514L, 0.6631226582407952023767854926667663L*sfct};
  if (13*xnum==6*den) return {-0.9709418174260520271569822762937892L, 0.2393156642875577671487537262602119L*sfct};
  // nothing found in the tables, use compile-time algorithm
  size_t q = (8*num+den)/(2*den);
  constexpr long double pi = 3.141592653589793238462643383279502884197L; //std::numbers::pi_v<long double>
  long double x = pi/2*(ptrdiff_t(4*num)-ptrdiff_t(q*den))/den,
              x2 = x*x, c = 0, s = 0;
  for (size_t n=15; n>0; --n)
    { c = -x2/((2*n-1)*(2*n))*(1+c); s = -x2/((2*n)*(2*n+1))*(1+s); }
  c += 1; s = x*(1+s);
  const ct_cs res[4] = {{c,s}, {-s,c}, {-c,-s}, {s,-c}};
  return res[q&3];
  }
DUCC0_CONSTEVAL bool ct_isprime(size_t n)
  {
  for (size_t d=2; d*d<=n; ++d) if (n%d==0) return false;
  return n>1;
  }
// first factor R1 of the split R=R1*R2 used by the codelet
DUCC0_CONSTEVAL size_t ct_split(size_t n)
  {
  size_t res=1;  // largest divisor d>1 with d*d<=n
  for (size_t d=2; d*d<=n; ++d) if (n%d==0) res=d;
  return res;
  }
template<size_t R, typename Tfs> struct SingletonTab
  { Tfs c[(R-1)/2][(R-1)/2], s[(R-1)/2][(R-1)/2]; };
template<size_t R, typename Tfs> DUCC0_CONSTEVAL SingletonTab<R,Tfs> ct_singleton()
  {
  SingletonTab<R,Tfs> res{};
  for (size_t j=0; j<(R-1)/2; ++j)
    for (size_t k=0; k<(R-1)/2; ++k)
      {
      auto v = ct_sincos((j+1)*(k+1), R);
      res.c[j][k] = Tfs(v.c); res.s[j][k] = Tfs(v.s);
      }
  return res;
  }

// multiply x by exp(-+2*pi*i*e/R)
template<size_t e, size_t R, bool fwd, typename Tfs, typename V>
  DUCC0_ALWAYS_INLINE Cmplx<V> twmul(const Cmplx<V> &x)
  {
  using C = Cmplx<V>;
  constexpr size_t m = e%R;
  if constexpr (m==0) return x;
  else if constexpr (2*m==R) return C(-x.r,-x.i);
  else if constexpr (4*m==R) return fwd ? C(x.i,-x.r) : C(-x.i,x.r);
  else if constexpr (4*m==3*R) return fwd ? C(-x.i,x.r) : C(x.i,-x.r);
  else if constexpr ((8*m)%R==0)  // odd multiple of 45 degrees: |cos|==|sin|
    {
    constexpr auto cs = ct_sincos(m,R);
    constexpr bool pc = cs.c>0, ps = (fwd ? -cs.s : cs.s)>0;
    constexpr Tfs h = Tfs(1.414213562373095048801688724209698L/2); //Tfs(std::numbers::sqrt2_v<long double>/2);
    V t1=x.r+x.i, t2=x.r-x.i;
    if constexpr (pc==ps) return C(t2*(pc ? h : -h), t1*(pc ? h : -h));
    else return C(t1*(pc ? h : -h), t2*(ps ? h : -h));
    }
  else
    {
    constexpr auto cs = ct_sincos(m,R);
    constexpr Tfs c = Tfs(cs.c), s = Tfs(fwd ? -cs.s : cs.s);
    return C(x.r*c-x.i*s, x.r*s+x.i*c);
    }
  }

// in-place DFT of length R, natural order in and out, fully unrolled
template<size_t R, bool fwd, typename Tfs, typename V>
  DUCC0_ALWAYS_INLINE void dft(array<Cmplx<V>,R> &x)
  {
  using C = Cmplx<V>;
  if constexpr (R==1) {}
  else if constexpr (R==2)
    { C t=x[0]; x[0]=t+x[1]; x[1]=t-x[1]; }
  else if constexpr (ct_isprime(R))  // Singleton's algorithm
    {
    static constexpr size_t h=(R-1)/2;  // "static" added for MSVC
    constexpr auto cs = ct_singleton<R,Tfs>();
    array<C,h> t, d;
    static_for<h>([&](auto j) DUCC0_LAMBDA_INLINE{ t[j]=x[j+1]+x[R-1-j]; d[j]=x[j+1]-x[R-1-j]; });
    C x0=x[0];
    static_for<h>([&](auto j) DUCC0_LAMBDA_INLINE{ x[0]+=t[j]; });
    static_for<h>([&](auto k) DUCC0_LAMBDA_INLINE
      {
      C a=x0+t[0]*cs.c[0][k], b=d[0]*cs.s[0][k];
      static_for<h-1>([&](auto j) DUCC0_LAMBDA_INLINE{ a+=t[j+1]*cs.c[j+1][k]; b+=d[j+1]*cs.s[j+1][k]; });
      // with ib=i*b, the same operation in real and imaginary part: GCC
      // cannot vectorize loops over scalar data otherwise
      C ib(-b.i, b.r);
      x[k+1] = fwd ? a-ib : a+ib;
      x[R-1-k] = fwd ? a+ib : a-ib;
      });
    }
  else  // Cooley-Tukey, R = R1*R2
    {
    static constexpr size_t R1=ct_split(R), R2=R/R1;  // "static" added for MSVC
    array<C,R> t;
    static_for<R2>([&](auto n2) DUCC0_LAMBDA_INLINE
      {
      array<C,R1> y;
      static_for<R1>([&](auto n1) DUCC0_LAMBDA_INLINE{ y[n1]=x[n1*R2+n2]; });
      dft<R1,fwd,Tfs>(y);
      static_for<R1>([&](auto k1) DUCC0_LAMBDA_INLINE
        { t[n2*R1+k1]=twmul<remove_reference_t<decltype(n2)>::value*decltype(k1)::value,R,fwd,Tfs>(y[k1]); });
      });
    static_for<R1>([&](auto k1) DUCC0_LAMBDA_INLINE
      {
      array<C,R2> z;
      static_for<R2>([&](auto n2) DUCC0_LAMBDA_INLINE{ z[n2]=t[n2*R1+k1]; });
      dft<R2,fwd,Tfs>(z);
      static_for<R2>([&](auto k2) DUCC0_LAMBDA_INLINE{ x[k1+R1*k2]=z[k2]; });
      });
    }
  }
/* Singleton's algorithm for an odd length n known at run time, O(n^2): from
   t[j]=x[j+1]+x[n-1-j] and t[h+j]=x[j+1]-x[n-1-j] (j<h=(n-1)/2) it passes to
   f(k,a,b), k=1..h, a=x0+sum_j t[j]*cos(2pi(j+1)k/n) and b=sum_j t[h+j]*sin(..);
   the outputs are a-+ib (k) and a+-ib (n-k). cs[m] = exp(2*pi*i*m/n).
   singleton_block does this for K consecutive k at once: the sums of a single
   k would leave most of the CPU's FMA units waiting for the previous term. */
template<size_t K, typename Tfs, typename C, size_t M, typename F>
  DUCC0_ALWAYS_INLINE void singleton_block(size_t k, const array<C,M> &t, const C &x0, size_t n, const Cmplx<Tfs> *cs, F &&f)
  {
  const size_t h=(n-1)/2;
  array<C,K> a, b;
  array<size_t,K> m;
  static_for<K>([&](auto i) DUCC0_LAMBDA_INLINE
    { m[i]=k+i; a[i]=x0+t[0]*cs[k+i].r; b[i]=t[h]*cs[k+i].i; });
  for (size_t j=1; j<h; ++j)
    static_for<K>([&](auto i) DUCC0_LAMBDA_INLINE
      { m[i]+=k+i; m[i]-=(m[i]>=n) ? n : 0; a[i]+=t[j]*cs[m[i]].r; b[i]+=t[h+j]*cs[m[i]].i; });
  static_for<K>([&](auto i) DUCC0_LAMBDA_INLINE{ f(k+i, a[i], b[i]); });
  }
/* GCC on x86 keeps the sums of four such chains on the stack if they are pairs
   of floats (a single complex value or two SIMD lanes); then one at a time is
   faster (Ryzen 7840U, c2c and r2c f32 of length 2p and 3p: up to 1.8x). */
template<typename T> constexpr inline size_t vec_bytes = sizeof(T);
template<typename T> constexpr inline size_t vec_bytes<Cmplx<T>> = is_arithmetic_v<T> ? 2*sizeof(T) : sizeof(T);
template<typename Tfs, typename C> constexpr inline bool singleton_blocked =
#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__)
  !(is_same_v<Tfs,float> && (vec_bytes<C> == 8));
#else
  true;
#endif
template<typename Tfs, typename C, size_t M, typename F>
  DUCC0_ALWAYS_INLINE void singleton_rt(const array<C,M> &t, const C &x0, size_t n, const Cmplx<Tfs> *cs, F &&f)
  {
  const size_t h=(n-1)/2;
  size_t k=1;
  if constexpr (singleton_blocked<Tfs,C>)
    {
    for (; k+4<=h+1; k+=4) singleton_block<4>(k, t, x0, n, cs, f);
    if (k+2<=h+1) { singleton_block<2>(k, t, x0, n, cs, f); k+=2; }
    }
  for (; k<=h; ++k) singleton_block<1>(k, t, x0, n, cs, f);
  }
// in-place DFT of an odd length n<=M known at run time
template<bool fwd, typename Tfs, typename C, size_t M>
  DUCC0_ALWAYS_INLINE void dft_rt(array<C,M> &x, size_t n, const Cmplx<Tfs> *cs)
  {
  const size_t h=(n-1)/2;
  array<C,M> t;
  for (size_t j=0; j<h; ++j) { t[j]=x[j+1]+x[n-1-j]; t[h+j]=x[j+1]-x[n-1-j]; }
  const C x0=x[0];
  for (size_t j=0; j<h; ++j) x[0]+=t[j];
  singleton_rt(t, x0, n, cs, [&](size_t k, const C &a, const C &b) DUCC0_LAMBDA_INLINE
    {
    C ib(-b.i, b.r);
    x[k] = fwd ? a-ib : a+ib;
    x[n-k] = fwd ? a+ib : a-ib;
    });
  }

// vlen consecutive complex numbers in memory <-> one SIMD complex number
template<typename Tfv, typename Tfs> DUCC0_ALWAYS_INLINE Cmplx<Tfv> vload(const Cmplx<Tfs> *p)
  {
  constexpr size_t vlen = Tfv::size();
  auto q = reinterpret_cast<const Tfs *>(p);
  Tfv a=loadu<Tfv>(q), b=loadu<Tfv>(q+vlen);
  return {shuf<sh_even>(a,b), shuf<sh_odd>(a,b)};
  }
template<typename Tfv, typename Tfs> DUCC0_ALWAYS_INLINE void vstore(const Cmplx<Tfv> &x, Cmplx<Tfs> *p)
  {
  constexpr size_t vlen = Tfv::size();
  auto q = reinterpret_cast<Tfs *>(p);
  storeu(shuf<sh_zip_lo<vlen>>(x.r, x.i), q);
  storeu(shuf<sh_zip_hi<vlen>>(x.r, x.i), q+vlen);
  }
template<size_t vlen, typename Tfv> DUCC0_ALWAYS_INLINE void transpose(array<Cmplx<Tfv>,vlen> &v)
  {
  array<Tfv,vlen> re, im;
  static_for<vlen>([&](auto k) DUCC0_LAMBDA_INLINE{ re[k]=v[k].r; im[k]=v[k].i; });
  DUCC0_NAMESPACE::transpose(re); DUCC0_NAMESPACE::transpose(im);
  static_for<vlen>([&](auto k) DUCC0_LAMBDA_INLINE{ v[k]={re[k],im[k]}; });
  }

/* Primes without a codelet up to this one: the generic O(p^2) pass, for complex
   and real data. Larger ones: Rader or Bluestein. The limit is where they break
   even on average (Apple M4 and Zen 4 with SSE2, AVX2 and AVX-512); below, they
   also have 1.3 to 3 times the rounding error of the generic pass. */
constexpr size_t generic_max = 50;

/* Radix-R pass, with the DFT of length R generated at compile time, or, for
   R0==0, of an odd length R<=generic_max known at run time (the O(R^2) dft_rt).
   Indexing as in FFTPACK: input
   cc[i+ido*(j+R*k)], output ch[i+ido*(k+l1*j)], where output j>0 is
   multiplied by the twiddle w^(l1*i*j). exec works on interleaved complex
   data of any type, exec_planar on real and imaginary planes of scalar data,
   SIMD over vl consecutive butterflies (consecutive in memory, so without
   shuffles; the last pass, ido==1, gathers). */
template <size_t R0, typename Tfs> class cfftpR: public cfftpass_impl<cfftpR<R0,Tfs>,Tfs>
  {
  private:
    using typename cfftpass<Tfs>::Tcs;
    static constexpr size_t vl = fft1d_max_simdlen<Tfs>, L = R0 ? R0 : generic_max;  // L: capacity of the butterfly
    // compile-time loop count n, or 0 (a runtime loop) if the radix is not known at compile time
    static constexpr size_t ct(size_t n) { return R0 ? n : 0; }
    size_t l1, ido, ip;  // ip: the runtime radix (R0==0)
    /* twiddles w^(l1*i*(j+1)), i<ido, j<R-1, in blocks of vl values of i:
       real parts at w[wi(i,j)], imaginary parts vl entries later. The 2(R-1)
       twiddles of one i then lie close together, and the vl consecutive ones
       of one j load as a vector. One more block at wtail() holds those of
       the overlapping last vector of a row, i = ido-v .. ido-1. */
    aligned_array<Tfs> w;
    size_t wtail() const { return ((ido+vl-1)/vl)*(rdx()-1)*2*vl; }
    aligned_array<Tcs> cs;  // only for R0==0: cs[m] = exp(2*pi*i*m/R)
    size_t wi(size_t i, size_t j) const { return ((i/vl)*(rdx()-1)+j)*2*vl + i%vl; }
    DUCC0_ALWAYS_INLINE size_t rdx() const { if constexpr (R0>0) return R0; else return ip; }
    template<bool fwd, typename C> DUCC0_ALWAYS_INLINE void dftR(array<C,L> &x) const
      { if constexpr (R0>0) dft<R0,fwd,Tfs>(x); else dft_rt<fwd,Tfs>(x, ip, cs.data()); }

    /* not inlined since GCC seem to drop the restrict qualifiers. Scalar data
       does not rely on the compiler's vectorization of the loop over i (it
       failed for radix 5 and for the blocked twiddles), but takes the
       explicit SIMD path of the planar passes with interleaved data. */
    template<bool fwd, typename Tcd> DUCC0_NOINLINE Tcd *exec_ (Tcd *cc, Tcd *ch,
      Tcd * /*buf*/, size_t /*nthreads*/) const
      {
      const size_t R = rdx();
      if constexpr (is_same_v<Tcd,Tcs>)  // scalar data: explicit SIMD over i, as for planes
        {
        exec_planar_<fwd,true,true>(reinterpret_cast<const Tfs *>(cc), reinterpret_cast<Tfs *>(ch));
        return ch;
        }
      else
        {
        if (cc==ch)  // SIMD data, requested by the caller: in place, only possible for l1==1
          {
          MR_assert(l1==1, "in-place pass needs l1==1");
          for (size_t i=0; i<ido; ++i)  // every butterfly reads and writes the same places
            {
            array<Tcd,L> x;
            xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ x[j]=cc[i+ido*j]; });
            dftR<fwd>(x);
            cc[i]=x[0];
            const Tfs *wp = w.data()+wi(i,0);
            xfor<ct(R0-1)>(R-1, [&](auto j) DUCC0_LAMBDA_INLINE
              { cc[i+ido*(j+1)]=x[j+1].template special_mul<fwd>(Tcs(wp[2*vl*j], wp[2*vl*j+vl])); });
            }
          return cc;
          }
        const size_t so = ido*l1;
        for (size_t k=0; k<l1; ++k)
          {
          // few base pointers: otherwise the compiler runs out of registers for them
          const Tcd * DUCC0_RESTRICT cck = cc+ido*R*k;
          Tcd * DUCC0_RESTRICT chk = ch+ido*k;
            {
            array<Tcd,L> x;
            xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ x[j]=cck[ido*j]; });
            dftR<fwd>(x);
            xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ chk[so*j]=x[j]; });
            }
          for (size_t i=1; i<ido; ++i)
            {
            array<Tcd,L> x;
            xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ x[j]=cck[i+ido*j]; });
            dftR<fwd>(x);
            chk[i]=x[0];
            const Tfs *wp = w.data()+wi(i,0);
            xfor<ct(R0-1)>(R-1, [&](auto j) DUCC0_LAMBDA_INLINE
              { chk[i+so*(j+1)]=x[j+1].template special_mul<fwd>(Tcs(wp[2*vl*j], wp[2*vl*j+vl])); });
            }
          }
        return ch;
        }
      }

    // one (V=Tfs) or vl consecutive (V=SIMD) complex values at idx, from/to
    // planes of N values (imaginary at p+N) or interleaved complex numbers (il)
    template<typename V, bool il> DUCC0_ALWAYS_INLINE static Cmplx<V> ld(const Tfs *p, size_t N, size_t idx)
      {
      if constexpr (il)
        {
        auto c = reinterpret_cast<const Tcs *>(p);
        if constexpr (is_same_v<V,Tfs>) return c[idx]; else return vload<V>(c+idx);
        }
      else if constexpr (is_same_v<V,Tfs>) return Cmplx<V>(p[idx], p[N+idx]);
      else return Cmplx<V>(loadu<V>(p+idx), loadu<V>(p+N+idx));
      }
    template<typename V, bool il> DUCC0_ALWAYS_INLINE static void st(const Cmplx<V> &x, Tfs *p, size_t N, size_t idx)
      {
      if constexpr (il)
        {
        auto c = reinterpret_cast<Tcs *>(p);
        if constexpr (is_same_v<V,Tfs>) c[idx]=x; else vstore(x, c+idx);
        }
      else if constexpr (is_same_v<V,Tfs>) { p[idx]=x.r; p[N+idx]=x.i; }
      else { storeu(x.r, p+idx); storeu(x.i, p+N+idx); }
      }
    // one butterfly (V=Tfs) or vl consecutive ones (V=SIMD) at index i of transform k, twiddles at wp
    template<bool fwd, typename V, bool iin, bool iout> DUCC0_ALWAYS_INLINE void pstep(size_t i, size_t k,
      const Tfs *wp, const Tfs *in, Tfs *out) const
      {
      const size_t R=rdx(), N=R*l1*ido;
      array<Cmplx<V>,L> x;
      xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ x[j]=ld<V,iin>(in, N, i+ido*(j+R*k)); });
      dftR<fwd>(x);
      st<V,iout>(x[0], out, N, i+ido*k);
      xfor<ct(R0-1)>(R-1, [&](auto j) DUCC0_LAMBDA_INLINE
        { st<V,iout>(x[j+1].template special_mul<fwd>(ld<V,false>(wp+2*vl*j, vl, 0)), out, N, i+ido*(k+l1*(j+1))); });
      }
    template<bool fwd, bool iin, bool iout> void exec_planar_(const Tfs *in, Tfs *out) const
      {
      const size_t R=rdx(), N=R*l1*ido;
      // vectors of the widest width v that fits, see with_simd_upto (in!=out);
      // a single remaining butterfly is cheaper as a scalar than an overlapping
      // vector here (unlike in rfftpR)
      if constexpr (!iin)
        if (ido==1)  // inputs consecutive in j: transpose blocks of v transforms
          {
          size_t m = with_simd_upto<Tfs,1>(l1, [&](auto t, size_t m) DUCC0_LAMBDA_INLINE
            {
            using Tfv = decltype(t);
            for (size_t k0=0; k0<m; k0+=Tfv::size())
              {
              size_t k = min<size_t>(k0, m-Tfv::size());
              array<Tfv,L> xr, xi;
              vgather<R0>(in+R*k, xr, R);
              vgather<R0>(in+N+R*k, xi, R);
              array<Cmplx<Tfv>,L> x;
              xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ x[j]=Cmplx<Tfv>(xr[j], xi[j]); });
              dftR<fwd>(x);
              xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ st<Tfv,iout>(x[j], out, N, k+l1*j); });
              }
            });
          for (size_t k=m; k<l1; ++k) pstep<fwd,Tfs,iin,iout>(0, k, w.data(), in, out);
          return;
          }
      size_t m = with_simd_upto<Tfs,1>(ido, [&](auto t, size_t m) DUCC0_LAMBDA_INLINE
        {
        constexpr size_t v = decltype(t)::size();
        for (size_t k=0; k<l1; ++k)
          for (size_t i=0; i<m; i+=v)
            {
            bool last = i+v>m;  // then m==ido
            pstep<fwd,decltype(t),iin,iout>(last ? m-v : i, k, w.data()+(last ? wtail() : wi(i,0)), in, out);
            }
        });
      if (m<ido)
        for (size_t k=0; k<l1; ++k)
          for (size_t i=m; i<ido; ++i) pstep<fwd,Tfs,iin,iout>(i, k, w.data()+wi(i,0), in, out);
      }

  public:
    cfftpR(size_t l1_, size_t ido_, const Troots<Tfs> &roots, size_t ip_=R0)
      : l1(l1_), ido(ido_), ip(ip_), w(((ido+vl-1)/vl+1)*(ip-1)*2*vl), cs(R0 ? 0 : ip)
      {
      const size_t R=rdx();
      MR_assert((R0>0) || ((R&1) && (R>=3) && (R<=L)), "bad runtime radix");
      size_t N=R*l1*ido;
      size_t rfct = roots->size()/N;
      MR_assert(roots->size()==N*rfct, "mismatch");
      size_t v=0;  // width of the last vector (see exec_planar_)
      with_simd_upto<Tfs,1>(ido, [&](auto t, size_t) { v=decltype(t)::size(); });
      Tfs *wt = w.data()+wtail();
      for (size_t i=0; i<ido; ++i)
        for (size_t j=0; j<R-1; ++j)
          {
          auto x = (*roots)[rfct*(j+1)*l1*i];
          w[wi(i,j)] = x.r; w[wi(i,j)+vl] = x.i;
          if (i+v>=ido) { wt[2*vl*j+i+v-ido] = x.r; wt[2*vl*j+i+v-ido+vl] = x.i; }
          }
      for (size_t m=0; m<cs.size(); ++m) cs[m] = (*roots)[rfct*l1*ido*m];
      }

    virtual size_t bufsize() const { return 0; }
    virtual bool needs_copy() const { return true; }
    virtual size_t footprint() const { return w.size()*sizeof(Tfs)+cs.size()*sizeof(Tcs); }
    virtual string describe() const { return R0 ? to_string(R0) : "dft"+to_string(ip); }
    virtual bool planar() const { return true; }
    virtual bool exec_oop(const Tcs *in, Tcs *out, Tcs * /*buf*/, Tfs fct, bool fwd, size_t /*nthreads*/) const
      {
      if ((in==out) || (l1*ido!=1)) return false;
      auto pin = reinterpret_cast<const Tfs *>(in);
      auto pout = reinterpret_cast<Tfs *>(out);
      fwd ? exec_planar_<true,true,true>(pin,pout) : exec_planar_<false,true,true>(pin,pout);
      if (fct!=Tfs(1))
        for (size_t i=0; i<rdx(); ++i) out[i]*=fct;
      return true;
      }
    virtual void exec_planar(const Tfs *in, Tfs *out, bool fwd, bool iin, bool iout) const
      {
      MR_assert(!(iin&&iout), "cannot convert input and output in one pass");
      if (iin) fwd ? exec_planar_<true,true,false>(in,out) : exec_planar_<false,true,false>(in,out);
      else if (iout) fwd ? exec_planar_<true,false,true>(in,out) : exec_planar_<false,false,true>(in,out);
      else fwd ? exec_planar_<true,false,false>(in,out) : exec_planar_<false,false,false>(in,out);
      }

    friend cfftpass_impl<cfftpR<R0,Tfs>,Tfs>;
  };

/* Single 1-D transform of length N=vlen*M, SIMD over the whole transform:
   x[l+vlen*i] is put into lane l of SIMD element i, the M-point transforms of
   all lanes run with the ordinary passes, then for blocks of vlen outputs
   the lanes are twiddled, transposed and combined by a vlen-point DFT. */
template <size_t vlen, typename Tfs> class cfftp_soa: public cfftpass<Tfs>
  {
  private:
    using typename cfftpass<Tfs>::Tcs;
    using Tfv = typename simd_select<Tfs,vlen>::type;
    using Tcv = Cmplx<Tfv>;
    size_t N, M;
    vector<Tcpass<Tfs>> passes;  // the M-point plan, split into its passes if one is fused
    size_t rlast=0;     // radix of the last pass, which runs fused with the final step
    size_t rfirst=0;    // radix of the first pass, which reads src (if src!=dst)
    aligned_array<Tcs> tw1;  // twiddles of that pass: tw1[i+ido*j] = w_M^(i*(j+1))
    aligned_array<Tcv> tw;  // lane l of tw[k] holds w_N^(l*k)
    size_t bufsz;

  public:
    /* one transform per line in general_nd: if N is divisible by 16 and the line
       is long enough. Such a plan has all SIMD lanes (for float with 16 lanes:
       from N=256 on); with fewer lanes than SIMD over lines it was up to 1.7x
       slower. Minimum length: up to 32-byte vectors, SIMD over lines is faster
       or equal for most shorter lines (Apple M4; Ryzen 7840U with SSE2, AVX2,
       AVX-512). */
    virtual bool rowwise() const
      {
      constexpr size_t minlen = (fft1d_max_simdlen<Tfs>*sizeof(Tfs)<=32) ? 513 : 64;
      return (N>=minlen) && (N%16==0);
      }

  private:
    // whether exec_ct_ may exist for length m: for m>=4*vlen, make_pass prefers
    // a plan with 2*vlen lanes, if there are such SIMD types
    static constexpr bool ct_M_ok(size_t m)
      { return (m>=vlen) && ((m<4*vlen) || (vlen==fft1d_max_simdlen<Tfs>)); }
    // f(integral_constant M) if exec_ct_ exists for M (32 spills, but is still faster); else false
    template<typename F> DUCC0_ALWAYS_INLINE bool with_ct_M(F &&f) const
      {
      return ct_M_ok(M) && with_value<4,8,12,16,24,32>(M, [&](auto m) DUCC0_LAMBDA_INLINE
        { if constexpr (ct_M_ok(m)) f(m); });
      }
    /* M==Mc known at compile time: everything in registers, no inner plan
       (not inlined: inlined into exec_, it made the other lengths slower) */
    template<size_t Mc, bool fwd> DUCC0_NOINLINE void exec_ct_(const Tcs *src, Tcs *dst, Tfs fct) const
      {
      array<Tcv,Mc> x;
      static_for<Mc>([&](auto i) DUCC0_LAMBDA_INLINE{ x[i] = vload<Tfv>(src+vlen*i); });
      dft<Mc,fwd,Tfs>(x);
      static_for<(Mc+vlen-1)/vlen>([&](auto ib) DUCC0_LAMBDA_INLINE
        {
        constexpr size_t b = min(decltype(ib)::value*vlen, Mc-vlen);  // last block overlapping
        block<fwd>(x.data()+b, b, dst, fct);
        });
      }
    // src and dst may be the same array
    template<bool fwd> void run(const Tcs *src, Tcs *dst, Tcs *sbuf, Tfs fct, size_t nthreads) const
      {
      if (!with_ct_M([&](auto m) DUCC0_LAMBDA_INLINE { exec_ct_<m,fwd>(src, dst, fct); }))
        exec_<fwd>(src, dst, sbuf, fct, nthreads);
      }
    // final step for one block: in[t] = res[b+t], t<vlen
    template<bool fwd> DUCC0_ALWAYS_INLINE void block(const Tcv *in, size_t b, Tcs *dst, Tfs fct) const
      {
      array<Tcv,vlen> x;
      static_for<vlen>([&](auto t) DUCC0_LAMBDA_INLINE{ x[t] = in[t].template special_mul<fwd>(tw[b+t]); });
      transpose(x);
      dft<vlen,fwd,Tfs>(x);
      if (fct!=Tfs(1))
        static_for<vlen>([&](auto k2) DUCC0_LAMBDA_INLINE{ x[k2] *= fct; });
      static_for<vlen>([&](auto k2) DUCC0_LAMBDA_INLINE{ vstore(x[k2], dst+b+M*k2); });
      }
    /* the last inner pass (radix R, ido 1: inputs in[j+R*k], outputs k+Q*j) and
       the final step, in tiles of vlen consecutive k: their outputs are R whole
       blocks, which stay in L1 */
    template<size_t R, bool fwd> DUCC0_NOINLINE void last_(const Tcv *in, Tcs *dst, Tfs fct) const
      {
      const size_t Q = M/R;
      array<Tcv,R*vlen> tile;
      for (size_t k0=0; k0<Q; k0+=vlen)
        {
        for (size_t t=0; t<vlen; ++t)
          {
          array<Tcv,R> x;
          static_for<R>([&](auto j) DUCC0_LAMBDA_INLINE{ x[j] = in[j+R*(k0+t)]; });
          dft<R,fwd,Tfs>(x);
          static_for<R>([&](auto j) DUCC0_LAMBDA_INLINE{ tile[j*vlen+t] = x[j]; });
          }
        for (size_t j=0; j<R; ++j) block<fwd>(tile.data()+j*vlen, k0+Q*j, dst, fct);
        }
      }
    /* the first inner pass (radix R, l1==1) reading the interleaved input
       directly: no separate deinterleaving sweep */
    template<size_t R, bool fwd> DUCC0_NOINLINE void first_(const Tcs *src, Tcv *out) const
      {
      const size_t ido = M/R;
      for (size_t i=0; i<ido; ++i)
        {
        array<Tcv,R> x;
        static_for<R>([&](auto j) DUCC0_LAMBDA_INLINE{ x[j] = vload<Tfv>(src+vlen*(i+ido*j)); });
        dft<R,fwd,Tfs>(x);
        out[i] = x[0];
        static_for<R-1>([&](auto j) DUCC0_LAMBDA_INLINE
          { out[i+ido*(j+1)] = x[j+1].template special_mul<fwd>(tw1[i+ido*j]); });
        }
      }
    template<bool fwd> void exec_(const Tcs *src, Tcs *dst, Tcs *sbuf, Tfs fct, size_t nthreads) const
      {
      auto xbuf = reinterpret_cast<uintptr_t>(sbuf);
      xbuf = (xbuf+alignof(Tcv)-1) & ~uintptr_t(alignof(Tcv)-1);
      Tcv *cc2 = reinterpret_cast<Tcv *>(xbuf);
      cc2 += skew(src, cc2);
      Tcv *ch2 = cc2+M;
      ch2 += skew(cc2, ch2);
      Tcv *buf2 = ch2+M;
      Tcv *p1=cc2, *p2=ch2;
      size_t n0=0;
      if (rfirst && (src!=dst))
        {
        with_value<2,4,8>(rfirst, [&](auto r) DUCC0_LAMBDA_INLINE { first_<r,fwd>(src, p1); });
        n0 = 1;
        }
      else  // a separate sweep: for rows from main memory (src==dst on the N-D path)
        // R streams in the first pass were slower
        for (size_t i=0; i<M; ++i)
          cc2[i] = vload<Tfv>(src+vlen*i);
      for (size_t n=n0; n<passes.size(); ++n)  // the first pass of a split plan in place
        if (passes[n]->exec(p1, ((n==0) && (rfirst|rlast)) ? p1 : p2, buf2, fwd, nthreads)==p2) swap(p1,p2);
      if (with_value<4,8>(rlast, [&](auto r) DUCC0_LAMBDA_INLINE { last_<r,fwd>(p1, dst, fct); })) return;
      size_t b=0;
      for (; b+vlen<=M; b+=vlen) block<fwd>(p1+b, b, dst, fct);
      if (b<M) block<fwd>(p1+M-vlen, M-vlen, dst, fct);  // recompute an overlapping last block
      }
    virtual void *vexec(const type_index &ti, void *in, void * /*copy*/, void *buf,
      bool fwd, size_t nthreads=1) const
      {
      static const auto tics = tidx<Tcs *>();
      MR_assert(ti==tics, "bad input type");
      auto in1 = static_cast<Tcs *>(in);
      auto buf1 = static_cast<Tcs *>(buf);
      fwd ? run<true>(in1, in1, buf1, Tfs(1), nthreads) : run<false>(in1, in1, buf1, Tfs(1), nthreads);
      return in1;
      }

  public:
    cfftp_soa(size_t n, const Troots<Tfs> &roots)
      : N(n), M(n/vlen), tw(M)
      {
      MR_assert((N==M*vlen) && (M>=vlen), "bad length for cfftp_soa");
      /* the last pass fused with the final step, if its radix has a kernel and
         the tiles are whole; only while input, buffers and output fit the L2
         (beyond, the tiles' R*vlen output streams were slower).
         Known cost: rows of a large array in place with 8 threads (bandwidth-
         bound) were slightly slower: these streams lower the L1 prefetcher's
         coverage of the next row's read. Fewer threads, larger tiles, software
         prefetch and buffered output did not help.
         Under the same L2 rule, the first pass (radix 2, 4 or 8) of a single
         transform (src!=dst) reads src itself (first_). */
      auto factors = cfftpass<Tfs>::factorize(M);
      bool l2 = 4*N*sizeof(Tcs)<=cache_info().l2;
      /* factorize sorts a radix 9 after an 8: move a radix 8 or 4 last instead,
         so that it can be fused (but keep a power of two first). With a
         factor 11 or more last, the last pass is not fused. */
      if (l2 && (factors.back()==9))
        for (size_t rr: {size_t(8), size_t(4)})
          if (auto it=find(factors.begin(), factors.end(), rr); (it!=factors.end())
            && ((M/rr)%vlen==0) && ((it!=factors.begin()) || ((factors[1]&(factors[1]-1))==0)))
            { rotate(it, it+1, factors.end()); break; }
      size_t r = factors.back(), r0 = factors[0];
      if (l2 && cfftpass<Tfs>::many_streams_ok(M)  // r*vlen output streams
        && ((r==4) || (r==8)) && ((M/r)%vlen==0)) rlast = r;
      if (l2 && (factors.size()>1) && ((r0==2) || (r0==4) || (r0==8))) rfirst = r0;
      if (rlast || rfirst)
        for (size_t i=0, l1=1; i+(rlast>0)<factors.size(); l1*=factors[i++])
          passes.push_back(cfftpass<Tfs>::make_pass(l1, M/(factors[i]*l1), factors[i], roots));
      else
        passes.push_back(cfftpass<Tfs>::make_pass(1,1,M,roots));
      size_t rfct = roots->size()/N;
      MR_assert(roots->size()==N*rfct, "mismatch");
      if (rfirst)
        {
        const size_t ido = M/rfirst;
        tw1.realloc((rfirst-1)*ido);
        for (size_t j=0; j+1<rfirst; ++j)
          for (size_t i=0; i<ido; ++i)
            tw1[i+ido*j] = (*roots)[rfct*vlen*i*(j+1)];
        }
      for (size_t k=0; k<M; ++k)
        for (size_t l=0; l<vlen; ++l)
          {
          auto w = (*roots)[(rfct*k)*l];  // l*k < N
          tw[k].r[l] = w.r; tw[k].i[l] = w.i;
          }
      // in units of Tcs
      size_t pbuf = 0;
      for (const auto &p: passes) pbuf = max(pbuf, p->bufsize());
      bufsz = (2*M+pbuf)*vlen + 2*vlen + 2*4096/sizeof(Tcs);
      }
    virtual string describe() const
      {
      vector<string> subs;  // the M-point plan: passes, and the fused last pass if there is one
      for (const auto &p: passes) subs.push_back(p->describe());
      if (rlast) subs.push_back(to_string(rlast));
      return describe_tree("cfftp_soa<"+to_string(vlen)+">("+to_string(N)+"="+to_string(vlen)+"x"
        +to_string(M)+(rfirst ? ", first pass reads src" : "")+(rlast ? ", last pass fused" : "")+")", subs);
      }
    virtual size_t bufsize() const { return bufsz; }
    virtual bool needs_copy() const { return false; }
    virtual size_t footprint() const
      {
      size_t res = tw.size()*sizeof(Tcv) + tw1.size()*sizeof(Tcs);
      for (const auto &p: passes) res += p->footprint();
      return res;
      }
    virtual bool exec_oop(const Tcs *in, Tcs *out, Tcs *buf, Tfs fct, bool fwd, size_t nthreads) const
      {
      fwd ? run<true>(in, out, buf, fct, nthreads) : run<false>(in, out, buf, fct, nthreads);
      return true;
      }
  };

template <typename Tfs> class cfftpblue: public cfftpass_impl<cfftpblue<Tfs>,Tfs>
  {
  private:
    using typename cfftpass<Tfs>::Tcs;

    const size_t l1, ido, ip;
    const size_t ip2;
    const Tcpass<Tfs> subplan;
    aligned_array<Tcs> wa, bk, bkf;
    size_t bufsz;
    bool need_cpy;

    auto WA(size_t x, size_t i) const
      { return wa[i-1+x*(ido-1)]; }

    template<bool fwd, typename Tcd> Tcd *exec_
      (Tcd * DUCC0_RESTRICT cc, Tcd * DUCC0_RESTRICT ch,
       Tcd * DUCC0_RESTRICT buf, size_t nthreads) const
      {
      Tcd *akf = buf;
      Tcd *akf2 = subplan->needs_copy() ? (buf+ip2) : akf;
      Tcd *subbuf = akf2+ip2;

      auto CH = [ch,this](size_t a, size_t b, size_t c) -> Tcd&
        { return ch[a+ido*(b+l1*c)]; };
      auto CC = [cc,this](size_t a, size_t b, size_t c) -> Tcd&
        { return cc[a+ido*(b+ip*c)]; };

//FIXME: parallelize here?
      for (size_t k=0; k<l1; ++k)
        for (size_t i=0; i<ido; ++i)
          {
          /* initialize a_k and FFT it */
          for (size_t m=0; m<ip; ++m)
            special_mul<fwd>(CC(i,m,k),bk[m],akf[m]);
          auto zero = akf[0]*Tfs(0);
          for (size_t m=ip; m<ip2; ++m)
            akf[m]=zero;

          auto res = subplan->exec(akf, akf2, subbuf, true, nthreads);

          /* do the convolution */
          res[0] = res[0].template special_mul<!fwd>(bkf[0]);
          for (size_t m=1; m<(ip2+1)/2; ++m)
            {
            res[m] = res[m].template special_mul<!fwd>(bkf[m]);
            res[ip2-m] = res[ip2-m].template special_mul<!fwd>(bkf[m]);
            }
          if ((ip2&1)==0)
            res[ip2/2] = res[ip2/2].template special_mul<!fwd>(bkf[ip2/2]);

          /* inverse FFT */
          res = subplan->exec(res,(res==akf) ? akf2 : akf, subbuf, false, nthreads);

          /* multiply by b_k and write to output buffer */
          if (l1>1)
            {
            if (i==0)
              for (size_t m=0; m<ip; ++m)
                CH(0,k,m) = res[m].template special_mul<fwd>(bk[m]);
            else
              {
              CH(i,k,0) = res[0].template special_mul<fwd>(bk[0]);
              for (size_t m=1; m<ip; ++m)
                CH(i,k,m) = res[m].template special_mul<fwd>(bk[m]*WA(m-1,i));
              }
            }
          else
            {
            if (i==0)
              for (size_t m=0; m<ip; ++m)
                CC(0,m,0) = res[m].template special_mul<fwd>(bk[m]);
            else
              {
              CC(i,0,0) = res[0].template special_mul<fwd>(bk[0]);
              for (size_t m=1; m<ip; ++m)
                CC(i,m,0) = res[m].template special_mul<fwd>(bk[m]*WA(m-1,i));
              }
            }
          }

      return (l1>1) ? ch : cc;
      }

  public:
    cfftpblue(size_t l1_, size_t ido_, size_t ip_, const Troots<Tfs> &roots,
      bool vectorize=false, size_t nthreads=1)
      : l1(l1_), ido(ido_), ip(ip_),
        // a vectorized sub-transform wants a length divisible by 16 (cfftp_soa)
        ip2(vectorize ? util1d::good_size_cmplx(ip*2-1, 16) : util1d::good_size_cmplx(ip*2-1)),
        subplan(cfftpass<Tfs>::make_pass(ip2, vectorize, nthreads)), wa((ip-1)*(ido-1)),
        bk(ip), bkf(ip2/2+1)
      {
      size_t N=ip*l1*ido;
      auto rfct = roots->size()/N;
      MR_assert(roots->size()==N*rfct, "mismatch");
      for (size_t j=1; j<ip; ++j)
        for (size_t i=1; i<ido; ++i)
          wa[(j-1)*(ido-1)+i-1] = (*roots)[rfct*j*l1*i];

      /* initialize b_k */
      bk[0].Set(1, 0);
      size_t coeff=0;
      auto roots2 = ((roots->size()/(2*ip))*2*ip==roots->size()) ?
                    roots : make_shared<const UnityRoots<Tfs,Tcs>>(2*ip);
      size_t rfct2 = roots2->size()/(2*ip);
      for (size_t m=1; m<ip; ++m)
        {
        coeff+=2*m-1;
        if (coeff>=2*ip) coeff-=2*ip;
        bk[m] = (*roots2)[coeff*rfct2];
        }

      /* initialize the zero-padded, Fourier transformed b_k. Add normalisation. */
      aligned_array<Tcs> tbkf(ip2), tbkf2(ip2);
      Tfs xn2 = Tfs(1)/Tfs(ip2);
      tbkf[0] = bk[0]*xn2;
      for (size_t m=1; m<ip; ++m)
        tbkf[m] = tbkf[ip2-m] = bk[m]*xn2;
      for (size_t m=ip;m<=(ip2-ip);++m)
        tbkf[m].Set(0.,0.);
      aligned_array<Tcs> buf(subplan->bufsize());
      auto res = subplan->exec(tbkf.data(), tbkf2.data(), buf.data(), true);
      for (size_t i=0; i<ip2/2+1; ++i)
        bkf[i] = res[i];

      need_cpy = l1>1;
      bufsz = ip2*(1+subplan->needs_copy()) + subplan->bufsize();
      }

    virtual string describe() const
      { return describe_passes("cfftpblue("+to_string(ip)+" via "+to_string(ip2)+")", vector{subplan}); }
    virtual size_t bufsize() const { return bufsz; }
    virtual bool needs_copy() const { return need_cpy; }
    virtual size_t footprint() const
      { return subplan->footprint() + (wa.size()+bk.size()+bkf.size())*sizeof(Tcs); }

    friend cfftpass_impl<cfftpblue<Tfs>,Tfs>;
  };

/* Rader's algorithm: a DFT of prime length p is a cyclic convolution of
   length p-1 (input and output indices permuted by the powers of a primitive
   root g modulo p), which is computed with FFTs of length p-1. */
template <typename Tfs> class cfftprader: public cfftpass_impl<cfftprader<Tfs>,Tfs>
  {
  private:
    using typename cfftpass<Tfs>::Tcs;

    const size_t l1, ido, ip;
    const Tcpass<Tfs> subplan;
    aligned_array<Tcs> wa, cf;  // twiddles; FFT of the convolution kernel, scaled by 1/(ip-1)
// FIXME: gout is just a reversed gin with exception of index 0. Perhaps something can be optimized here.
    aligned_array<size_t> gin, gout;  // gin[r]=g^r mod ip, gout[q]=g^-q mod ip
    size_t bufsz;

    auto WA(size_t x, size_t i) const
      { return wa[i-1+x*(ido-1)]; }

    template<bool fwd, typename Tcd> Tcd *exec_
      (Tcd * DUCC0_RESTRICT cc, Tcd * DUCC0_RESTRICT ch,
       Tcd * DUCC0_RESTRICT buf, size_t nthreads) const
      {
      const size_t n = ip-1;
      Tcd *akf = buf;
      Tcd *akf2 = subplan->needs_copy() ? (buf+n) : akf;
      Tcd *subbuf = akf2+n;

      auto CH = [ch,this](size_t a, size_t b, size_t c) -> Tcd&
        { return ch[a+ido*(b+l1*c)]; };
      auto CC = [cc,this](size_t a, size_t b, size_t c) -> Tcd&
        { return cc[a+ido*(b+ip*c)]; };

      for (size_t k=0; k<l1; ++k)
        for (size_t i=0; i<ido; ++i)
          {
          auto x0 = CC(i,0,k);
          for (size_t r=0; r<n; ++r)
            akf[r] = CC(i,gin[r],k);
          auto res = subplan->exec(akf, akf2, subbuf, fwd, nthreads);
          auto X0 = x0+res[0];  // X[0] = x[0] + sum of the others
          for (size_t m=0; m<n; ++m)
            res[m] = res[m].template special_mul<!fwd>(cf[m]);
          res = subplan->exec(res, (res==akf) ? akf2 : akf, subbuf, !fwd, nthreads);
          auto out = [&](size_t m) -> Tcd& { return (l1>1) ? CH(i,k,m) : CC(i,m,0); };
          out(0) = X0;
          if (i==0)
            for (size_t q=0; q<n; ++q)
              out(gout[q]) = x0+res[q];
          else
            for (size_t q=0; q<n; ++q)
              out(gout[q]) = (x0+res[q]).template special_mul<fwd>(WA(gout[q]-1,i));
          }
      return (l1>1) ? ch : cc;
      }

  public:
    cfftprader(size_t l1_, size_t ido_, size_t ip_, const Troots<Tfs> &roots,
      bool vectorize=false, size_t nthreads=1)
      : l1(l1_), ido(ido_), ip(ip_),
        subplan(cfftpass<Tfs>::make_pass(ip-1, vectorize, nthreads)), wa((ip-1)*(ido-1)),
        cf(ip-1), gin(ip-1), gout(ip-1)
      {
      const size_t N=ip*l1*ido, n=ip-1;
      auto rfct = roots->size()/N;
      MR_assert(roots->size()==N*rfct, "mismatch");
      for (size_t j=1; j<ip; ++j)
        for (size_t i=1; i<ido; ++i)
          wa[(j-1)*(ido-1)+i-1] = (*roots)[rfct*j*l1*i];

      size_t g=2;  // primitive root: smallest g whose powers run through all of 1..ip-1
// MR FIXME: this looks slow! Perhaps there is a more efficient way to achieve this.
// See, e.g., https://cp-algorithms.com/algebra/primitive-root.html
      for (;; ++g)
        {
        size_t x=g, cnt=1;
        while (x!=1) { x=(x*g)%ip; ++cnt; }
        if (cnt==n) break;
        }
      for (size_t r=0, rx=0, pos=1; r<n; ++r, rx=n-r, pos=(pos*g)%ip)
        gin[r] = gout[rx] = pos;

      /* kernel c[m] = exp(-2 pi i g^-m/ip); store its forward FFT divided by n */
      auto rootsp = ((roots->size()%ip)==0) ?
                    roots : make_shared<const UnityRoots<Tfs,Tcs>>(ip);
      size_t rfctp = rootsp->size()/ip;
      aligned_array<Tcs> c(n), c2(n), sbuf(subplan->bufsize());
      for (size_t m=0; m<n; ++m)
        c[m] = (*rootsp)[gout[m]*rfctp].conj()*(Tfs(1)/Tfs(n));
      auto res = subplan->exec(c.data(), c2.data(), sbuf.data(), true);
      for (size_t m=0; m<n; ++m) cf[m] = res[m];

      bufsz = n*(1+subplan->needs_copy()) + subplan->bufsize();
      }

    virtual string describe() const
      { return describe_passes("cfftprader("+to_string(ip)+")", vector{subplan}); }
    virtual size_t bufsize() const { return bufsz; }
    virtual bool needs_copy() const { return l1>1; }
    virtual size_t footprint() const
      { return subplan->footprint() + (wa.size()+cf.size())*sizeof(Tcs) + 2*gin.size()*sizeof(size_t); }

    friend cfftpass_impl<cfftprader<Tfs>,Tfs>;
  };

template <typename Tfs> class cfft_multipass: public cfftpass_impl<cfft_multipass<Tfs>,Tfs>
  {
  private:
    using typename cfftpass<Tfs>::Tcs;
    static constexpr size_t bunchsize=8;

    const size_t l1, ido;
    size_t ip;
    size_t ist, ism;  // input strides of transform t and element m (see for_groups())
    vector<Tcpass<Tfs>> passes;
    size_t bufsz;
    bool need_cpy, planar;  // planar: all passes can work on re/im planes
    size_t rfct;
    Troots<Tfs> myroots;

    /* Runs all passes on p1, ping-ponging between p1 and p2; returns the
       pointer holding the result. With first_inplace, the first pass is asked
       to work in place (copy==in). */
    template<typename T> T *run_passes(T *p1, T *p2, T *buf, bool fwd,
      size_t nthreads=1, bool first_inplace=false) const
      {
      for (const auto &pass: passes)
        {
        if (pass->exec(p1, first_inplace ? p1 : p2, buf, fwd, nthreads)==p2)
          swap(p1, p2);
        first_inplace = false;
        }
      return p1;
      }

    // v multiplied by the twiddle factor for element m of transform i
    template<bool fwd, typename T> Cmplx<T> twiddle(const Cmplx<T> &v, size_t m, size_t i) const
      {
      if ((m==0) || (i==0)) return v;
      return v.template special_mul<fwd>((*myroots)[rfct*m*i]);
      }

    // a single transform (l1==ido==1)
    template<bool fwd, typename T> Cmplx<T> *exec_single(Cmplx<T> *cc, Cmplx<T> *ch,
      Cmplx<T> *buf, size_t nthreads) const
      {
      if constexpr (is_same_v<T,Tfs>)
        if (planar)  // scalar data: run the passes on real and imaginary planes
          {
          // (the first pass reads interleaved input, the last writes interleaved output)
          Tfs *pin=reinterpret_cast<Tfs *>(cc), *pout=reinterpret_cast<Tfs *>(ch);
          for (size_t n=0; n<passes.size(); ++n)
            {
            passes[n]->exec_planar(pin, pout, fwd, n==0, n+1==passes.size());
            swap(pin, pout);
            }
          return reinterpret_cast<Cmplx<T> *>(pin);
          }
      // With an odd number of codelet passes the result would end up in ch;
      // the first pass can run in place on SIMD data (requested by cc==ch),
      // which is faster and leaves the result in cc.
      bool first_inplace = planar && (passes.size()&1) && (passes.size()>1) && (!is_same_v<T,Tfs>);
      return run_passes(cc, ch, buf, fwd, nthreads, first_inplace);
      }

    /* The l1*ido>1 case: ntrans=l1*ido independent transforms of length ip
       (one of l1 and ido is 1). Element m of transform t is read from
       cc[t*ist+m*ism] and, multiplied by its twiddle factor, written to
       out[t+m*ntrans]: for ido==1 a transposition into ch, for l1==1 in place
       (the twiddle index is t%ido, i.e. 0 for ido==1).
       for_groups() runs body(t0, nt, work, tmp, wbuf) for groups of G
       transforms t0..t0+nt-1 on nthreads threads; each thread has its own
       scratch space: work (nslots*ip values), tmp (ip) and wbuf (the passes'
       buffer). */
    size_t tw_index(size_t t) const { return (ido==1) ? 0 : t; }

    template<typename Tw, typename F> void for_groups(size_t G, size_t nslots,
      size_t nthreads, F &&body) const
      {
      const size_t ntrans = l1*ido;
      execStatic((ntrans+G-1)/G, nthreads, 0, [&](auto &sched)
        {
        aligned_array<Tw> tbuf((nslots+1)*ip+32+bufsz);
        Tw *work=tbuf.data(), *tmp=work+nslots*ip+16, *wbuf=tmp+ip+16;
        while (auto rng=sched.getNext())
          for (auto g=rng.lo; g<rng.hi; ++g)
            body(g*G, min(G, ntrans-g*G), work, tmp, wbuf);
        });
      }

    // scalar data, SIMD available: the transforms of a group go into SIMD lanes
    template<bool fwd, typename Tfv> Tcs *exec_many_simd(Tcs *cc, Tcs *ch, size_t nthreads) const
      {
      using Tcv = Cmplx<Tfv>;
      constexpr size_t vlen = Tfv::size();
      const size_t ntrans = l1*ido;
      Tcs *out = (ido==1) ? ch : cc;
      for_groups<Tcv>(vlen, 1, nthreads, [&](size_t t0, size_t nt, Tcv *work, Tcv *tmp, Tcv *wbuf)
        {
        for (size_t m=0; m<ip; ++m)
          for (size_t n=0; n<vlen; ++n)
            {
            const auto &v = cc[min(t0+n, ntrans-1)*ist+m*ism];  // fill unused lanes
            work[m].r[n] = v.r;
            work[m].i[n] = v.i;
            }
        auto res = run_passes(work, tmp, wbuf, fwd);
        for (size_t m=0; m<ip; ++m)
          for (size_t n=0; n<nt; ++n)
            out[t0+n+m*ntrans] = twiddle<fwd>(Tcs(res[m].r[n], res[m].i[n]), m, tw_index(t0+n));
        });
      return out;
      }

    // data that is already SIMD (or no SIMD available): groups of bunchsize transforms
    template<bool fwd, typename T> Cmplx<T> *exec_many_scalar(Cmplx<T> *cc, Cmplx<T> *ch, size_t nthreads) const
      {
      using Tc = Cmplx<T>;
      const size_t ntrans = l1*ido;
      Tc *out = (ido==1) ? ch : cc;
      for_groups<Tc>(bunchsize, bunchsize, nthreads, [&](size_t t0, size_t nt, Tc *work, Tc *tmp, Tc *wbuf)
        {
        for (size_t m=0; m<ip; ++m)
          for (size_t n=0; n<nt; ++n)
            work[n*ip+m] = cc[(t0+n)*ist+m*ism];
        for (size_t n=0; n<nt; ++n)
          {
          auto res = run_passes(work+n*ip, tmp, wbuf, fwd);
          // (if res==work+n*ip, this works in place)
          for (size_t m=0; m<ip; ++m)
            work[n*ip+m] = twiddle<fwd>(res[m], m, tw_index(t0+n));
          }
        for (size_t m=0; m<ip; ++m)
          for (size_t n=0; n<nt; ++n)
            out[t0+n+m*ntrans] = work[n*ip+m];
        });
      return out;
      }

    template<bool fwd, typename T> Cmplx<T> *exec_(Cmplx<T> *cc, Cmplx<T> *ch,
      Cmplx<T> * buf, size_t nthreads) const
      {
      if ((l1==1) && (ido==1))
        return exec_single<fwd>(cc, ch, buf, nthreads);
      if constexpr (is_same_v<T,Tfs> && simd_exists<Tfs, fft1d_max_simdlen<Tfs>>)
        return exec_many_simd<fwd, typename simd_select<Tfs, fft1d_max_simdlen<Tfs>>::type>(cc, ch, nthreads);
      else
        return exec_many_scalar<fwd>(cc, ch, nthreads);
      }

  public:
    cfft_multipass(size_t l1_, size_t ido_, size_t ip_,
      const Troots<Tfs> &roots, bool vectorize=false)
      : l1(l1_), ido(ido_), ip(ip_), ist((ido==1) ? ip : 1), ism((ido==1) ? 1 : ido),
        bufsz(0), need_cpy(false), myroots(roots)
      {
      size_t N=ip*l1*ido;
      rfct = roots->size()/N;
      MR_assert(roots->size()==N*rfct, "mismatch");

      // up to 8 MB of data all passes run over the whole array; beyond that
      // the transform is split into two nested ones that fit the caches
      // better (measured on a 16 MB L3: splitting smaller arrays was up to 3x
      // slower, not splitting 13 MB and more up to 1.7x slower)
      size_t lim = (size_t(1)<<23)/sizeof(Cmplx<Tfs>);
      vector<size_t> factors;
      if (ip<=lim)
        factors = cfftpass<Tfs>::factorize(ip);
      else  // two packets of roughly equal size
        {
        factors.assign(2, 1);
        auto primes = util1d::prime_factors(ip);
        sort(primes.begin(), primes.end(), std::greater<size_t>());
        for (auto p: primes)
          factors[factors[0]>factors[1]] *= p;
        }
      size_t l1l=1;
      for (auto fct: factors)
        {
        // (several transforms are put into SIMD lanes: no longer scalar data)
        passes.push_back(cfftpass<Tfs>::make_pass(l1l, ip/(fct*l1l), fct, roots,
          vectorize && (l1==1) && (ido==1)));
        l1l*=fct;
        }
      planar = true;
      for (const auto &pass: passes)
        {
        bufsz = max(bufsz, pass->bufsize());
        need_cpy |= pass->needs_copy();
        planar &= pass->planar();
        }
      // several transforms: they use their own (per-thread) scratch space, not
      // buf; for ido==1 the result goes to ch
      MR_assert((l1==1) || (ido==1), "cfft_multipass: l1 or ido must be 1");
      if ((l1!=1)||(ido!=1))
        need_cpy=true;
      }

    virtual string describe() const
      { return describe_passes("cfft_multipass("+to_string(ip)+")", passes); }
    virtual size_t bufsize() const { return bufsz; }
    virtual bool needs_copy() const { return need_cpy; }
    virtual size_t footprint() const
      {
      size_t res = myroots->footprint();
      for (const auto &p: passes) res += p->footprint();
      return res;
      }
    // planar passes: the first reads in, the last writes out, and the ones in
    // between alternate between buf and out, so that the one before the last
    // writes buf
    virtual bool exec_oop(const Tcs *in, Tcs *out, Tcs *buf, Tfs fct, bool fwd, size_t /*nthreads*/) const
      {
      const size_t np = passes.size();
      if ((!planar) || (in==out) || (l1*ido!=1) || (np<2)) return false;
      auto pin = reinterpret_cast<const Tfs *>(in);
      for (size_t n=0; n<np; ++n)
        {
        auto pout = reinterpret_cast<Tfs *>(((n+1<np) && ((np-n)%2==0)) ? buf : out);
        passes[n]->exec_planar(pin, pout, fwd, n==0, n+1==np);
        pin = pout;
        }
      if (fct!=Tfs(1))
        for (size_t i=0; i<ip; ++i) out[i]*=fct;
      return true;
      }

    friend cfftpass_impl<cfft_multipass<Tfs>,Tfs>;
  };

/* A long single transform in four steps (make_pass). It runs its steps
   through general_axis, so it is defined in fftnd_impl.h, which includes this
   file: this file is only usable together with it. */
template<typename Tfs> class cfftp_fourstep;

/* n1 for a split n=n1*n2 into a four-step transform: the most balanced one
   with 16<=n1<=n2; 0 if there is none */
size_t fourstep_split(size_t n)
  {
  for (size_t d=size_t(std::sqrt(double(n))); d>=16; --d)
    if (n%d==0) return d;
  return 0;
  }

} // unnamed namespace

#if DUCC0_GCC142_ICE
// SIMD single-transform plan with vl lanes, if it exists and pays for length ip
template<size_t vl, typename Tfs> Tcpass<Tfs> make_soa(size_t ip, const Troots<Tfs> &roots)
  {
  if constexpr (use_simdlen<vl,Tfs>)
    if ((ip%vl==0) && (ip>=max<size_t>(vl*vl,16)))  // below 16 the plain codelet is faster
      return make_shared<cfftp_soa<vl,Tfs>>(ip, roots);
  return {};
  }
#endif

/* A pass of radix 8 over N elements reads and writes 8 streams at a distance of
   N/8 elements. If the power of two in N, times the element size, reaches the
   size of the L1, they fall into so few of its sets that they fill them. With
   vectors of 16 bytes (NEON, SSE2) an element is smaller than a cache line:
   then lines are evicted before they are complete, and have to be loaded
   again. (With longer vectors radix 8 remained faster.) */
template<typename Tfs> bool cfftpass<Tfs>::many_streams_ok(size_t N)
  {
  constexpr size_t elbytes = fft1d_max_simdlen<Tfs>*sizeof(Cmplx<Tfs>);
  const size_t pow2 = N & (~N+1);  // the largest power of two dividing N
  return (elbytes>32) || (pow2*elbytes<cache_info().l1);
  }

template<typename Tfs> Tcpass<Tfs> cfftpass<Tfs>::make_pass(size_t l1,
  size_t ido, size_t ip, const Troots<Tfs> &roots, bool vectorize, size_t nthreads)
  {
  MR_assert(ip>=1, "no zero-sized FFTs");
  if (vectorize && (l1==1) && (ido==1))  // a single transform of scalar data
    {
    /* On t threads four steps cost about 1.6 single-thread transforms spread
       over t threads plus three parallel regions (measured: 1.2 on Apple M4,
       where the threads share an L2, about 2 on Zen 4); a single-thread
       transform costs ~0.0135 ns per byte and log2(ip). */
    constexpr size_t fourstep_min_1thread=131072;
    const size_t bytes = ip*sizeof(Cmplx<Tfs>);
    const double t1 = 0.0135*double(bytes)*std::log2(double(ip));
    const bool threaded = (nthreads>1)
      && (t1*(1.-1.6/double(nthreads)) > 3.*parallel_region_cost_ns(nthreads));
    if (((ip>=fourstep_min_1thread) && (ip%16!=0)) || threaded)
      if (size_t n1=fourstep_split(ip))
        return make_shared<cfftp_fourstep<Tfs>>(n1, ip/n1, roots);
#if DUCC0_GCC142_ICE  // the lambda below crashes GCC 14.2
    constexpr size_t vl = fft1d_max_simdlen<Tfs>;  // try the full SIMD width first
    if (auto res = make_soa<vl,Tfs>(ip, roots)) return res;
#ifndef DUCC0_COMPACT_FFT
    if (auto res = make_soa<vl/2,Tfs>(ip, roots)) return res;
    if (auto res = make_soa<vl/4,Tfs>(ip, roots)) return res;
#endif
#else
    Tcpass<Tfs> res;
#ifdef DUCC0_COMPACT_FFT
    static_for<1>([&](auto s) DUCC0_LAMBDA_INLINE  // try the full SIMD width first
#else
    static_for<3>([&](auto s) DUCC0_LAMBDA_INLINE  // try the full SIMD width first
#endif
      {
      constexpr size_t vl = fft1d_max_simdlen<Tfs> >> decltype(s)::value;
      if constexpr (use_simdlen<vl,Tfs>)
        if ((!res) && (ip%vl==0) && (ip>=max<size_t>(vl*vl,16)))  // below 16 the plain codelet is faster
          res = make_shared<cfftp_soa<vl,Tfs>>(ip, roots);
      });
    if (res) return res;
#endif
    }

  if (ip==1) return make_shared<cfftp1<Tfs>>();
  if (cfftpass<Tfs>::factorize(ip).size()>1)  // several factors: one pass each
    return make_shared<cfft_multipass<Tfs>>(l1, ido, ip, roots, vectorize);
  switch(ip)  // a prime or a codelet radix
    {
    case  2: return make_shared<cfftpR< 2,Tfs>>(l1, ido, roots);
    case  3: return make_shared<cfftpR< 3,Tfs>>(l1, ido, roots);
    case  4: return make_shared<cfftpR< 4,Tfs>>(l1, ido, roots);
    case  5: return make_shared<cfftpR< 5,Tfs>>(l1, ido, roots);
    case  7: return make_shared<cfftpR< 7,Tfs>>(l1, ido, roots);
    case  8: return make_shared<cfftpR< 8,Tfs>>(l1, ido, roots);
#ifndef DUCC0_COMPACT_FFT
    case  9: return make_shared<cfftpR< 9,Tfs>>(l1, ido, roots);
#endif
    case 11: return make_shared<cfftpR<11,Tfs>>(l1, ido, roots);
#ifndef DUCC0_COMPACT_FFT
    case 13: return make_shared<cfftpR<13,Tfs>>(l1, ido, roots);
#endif
    }
  /* Larger primes: convolution algorithms, which plan their sub-transforms with
     make_pass. Rader needs FFTs of length ip-1; it wins when these need only
     codelet passes and can use SIMD lanes (ip-1 divisible by 4), otherwise
     Bluestein's padded power-of-two-like length is faster. */
  if (ip<=generic_max)
    return make_shared<cfftpR<0,Tfs>>(l1, ido, roots, ip);
#ifndef DUCC0_COMPACT_FFT
  if (((ip-1)%4==0) && (util1d::prime_factors(ip-1).back()<=13))
    return make_shared<cfftprader<Tfs>>(l1, ido, ip, roots, vectorize, nthreads);
#endif
  return make_shared<cfftpblue<Tfs>>(l1, ido, ip, roots, vectorize, nthreads);
  }

namespace {

/* (a+ib) = conj(c+id) * (e+if) */
template<typename T1, typename T2, typename T3> inline void MULPM
  (T1 &a, T1 &b, T2 c, T2 d, T3 e, T3 f)
  {  a=c*e+d*f; b=c*f-d*e; }

template <typename Tfs> class rfftp1: public rfftpass<Tfs>
  {
  private:
    virtual void *vexec(const type_index & /*ti*/, void * in, void * /*copy*/,
      void * /*buf*/, bool /*fwd*/, size_t /*nthreads*/) const
      { return in; }

  public:
    rfftp1() {}
    virtual size_t bufsize() const { return 0; }
    virtual bool needs_copy() const { return false; }
    virtual size_t footprint() const { return 0; }
    virtual string describe() const { return "1"; }
  };

/* Real radix-R pass (FFTPACK halfcomplex layout) on top of the complex DFT
   of length R generated at compile time, or, for R0==0, of an odd length R
   known at run time (dft_rt, as in cfftpR). Forward: cc[a+ido*(k+l1*j)] ->
   ch[a+ido*(j+R*k)], backward the other way. Index i=0 holds real values,
   (i-1,i) for even i>0 a complex value whose conjugate partner is stored
   mirrored at ido-i; for even R and even ido, i=ido-1 is real again. */
template <size_t R0, typename Tfs> class rfftpR: public rfftpass_impl<rfftpR<R0,Tfs>,Tfs>
  {
  private:
    using Tcs = Cmplx<Tfs>;
    static constexpr size_t vl = fft1d_max_simdlen<Tfs>, L = R0 ? R0 : generic_max;  // L: capacity of the butterfly
    static constexpr bool even = (R0>0) && ((R0&1)==0);
    // compile-time loop count n, or 0 (a runtime loop) if the radix is not known at compile time
    static constexpr size_t ct(size_t n) { return R0 ? n : 0; }
    size_t l1, ido, ip;  // ip: the runtime radix (R0==0)
    /* twiddles w^(l1*j*i/2), i=2,4,..<ido, j=1..R-1, in blocks of vl values of
       i (as in cfftpR): real parts at wa[wi(i/2-1,j-1)], imaginary parts vl later;
       one more block at wtail() for the overlapping last vector of a row */
    aligned_array<Tfs> wa;
    size_t wtail() const { return (((ido-1)/2+vl-1)/vl)*(rdx()-1)*2*vl; }
    aligned_array<Tcs> cs;  // only for R0==0: cs[m] = exp(2*pi*i*m/R)
    size_t wi(size_t q, size_t j) const { return ((q/vl)*(rdx()-1)+j)*2*vl + q%vl; }
    DUCC0_ALWAYS_INLINE size_t rdx() const { if constexpr (R0>0) return R0; else return ip; }
    template<bool fwd, typename C> DUCC0_ALWAYS_INLINE void dftR(array<C,L> &x) const
      { if constexpr (R0>0) dft<R0,fwd,Tfs>(x); else dft_rt<fwd,Tfs>(x, ip, cs.data()); }

    // one complex value at p (V==Tfd), or V::size() consecutive ones of scalar data, optionally reversed
    template<typename V, bool rev, typename Tfd> DUCC0_ALWAYS_INLINE static Cmplx<V> ld(const Tfd *p)
      {
      if constexpr (is_same_v<V,Tfd>) return Cmplx<V>(p[0], p[1]);
      else
        {
        auto x = vload<V>(reinterpret_cast<const Tcs *>(p));
        if constexpr (rev) return Cmplx<V>(shuf<sh_rev<V::size()>>(x.r,x.r), shuf<sh_rev<V::size()>>(x.i,x.i));
        else return x;
        }
      }
    template<typename V, bool rev, typename Tfd> DUCC0_ALWAYS_INLINE static void st(const Cmplx<V> &x, Tfd *p)
      {
      if constexpr (is_same_v<V,Tfd>) { p[0]=x.r; p[1]=x.i; }
      else if constexpr (rev)
        vstore(Cmplx<V>(shuf<sh_rev<V::size()>>(x.r,x.r), shuf<sh_rev<V::size()>>(x.i,x.i)), reinterpret_cast<Tcs *>(p));
      else vstore(x, reinterpret_cast<Tcs *>(p));
      }
    template<typename V, typename Tfd> DUCC0_ALWAYS_INLINE static auto tw(const Tfs *wp, size_t j)
      {
      const Tfs *p = wp+2*vl*j;
      if constexpr (is_same_v<V,Tfd>) return Tcs(p[0], p[vl]);
      else return Cmplx<V>(loadu<V>(p), loadu<V>(p+vl));
      }
    /* the butterfly at i (V==Tfd), or the V::size() ones starting there (scalar
       data); complex values at (i-1,i), partners mirrored at (ido-i-1,ido-i);
       c, o: block k of input, output; wp: twiddles */
    template<bool fwd, typename V, typename Tfd> DUCC0_ALWAYS_INLINE void bfly(const Tfd *c, Tfd *o, size_t i,
      const Tfs *wp) const
      {
      constexpr size_t n = is_same_v<V,Tfd> ? 1 : sizeof(V)/sizeof(Tfs);
      const size_t R=rdx(), so=ido*l1, im=ido-i-1-2*(n-1);  // im: lowest index of the mirrored values
      array<Cmplx<V>,L> x;
      if constexpr (fwd)
        {
        x[0]=ld<V,false>(c+i-1);
        xfor<ct(R0-1)>(R-1, [&](auto j) DUCC0_LAMBDA_INLINE
          { x[j+1]=ld<V,false>(c+i-1+so*(j+1)).template special_mul<true>(tw<V,Tfd>(wp,j)); });
        dftR<true>(x);
        xfor<ct((R0+1)/2)>((R+1)/2, [&](auto m) DUCC0_LAMBDA_INLINE{ st<V,false>(x[m], o+i-1+ido*2*m); });
        xfor<ct(R0/2)>(R/2, [&](auto m) DUCC0_LAMBDA_INLINE
          { st<V,true>(Cmplx<V>(x[R-1-m].r, -x[R-1-m].i), o+im+ido*(2*m+1)); });
        }
      else
        {
        xfor<ct((R0+1)/2)>((R+1)/2, [&](auto m) DUCC0_LAMBDA_INLINE{ x[m]=ld<V,false>(c+i-1+ido*2*m); });
        xfor<ct(R0/2)>(R/2, [&](auto m) DUCC0_LAMBDA_INLINE
          { auto y=ld<V,true>(c+im+ido*(2*m+1)); x[R-1-m]=Cmplx<V>(y.r, -y.i); });
        dftR<false>(x);
        st<V,false>(x[0], o+i-1);
        xfor<ct(R0-1)>(R-1, [&](auto j) DUCC0_LAMBDA_INLINE
          { st<V,false>(x[j+1].template special_mul<false>(tw<V,Tfd>(wp,j)), o+i-1+so*(j+1)); });
        }
      }

    /* DFT of R reals y[j] in place, result in halfcomplex order: X0.r, X1.r,
       X1.i, ..., (X(R/2).r for even R); backward the inverse (unnormalized).
       For runtime R Singleton's algorithm on real data: half the work of the
       complex DFT, whose zero imaginary parts the compiler can only fold
       for compile-time R. */
    template<bool fwd, typename V> DUCC0_ALWAYS_INLINE void redge(array<V,L> &y) const
      {
      const size_t R=rdx(), h=(R-1)/2;
      const V zero(Tfs(0));
      if constexpr (R0>0)
        {
        array<Cmplx<V>,L> x;
        if constexpr (fwd)
          {
          static_for<R0>([&](auto j) DUCC0_LAMBDA_INLINE{ x[j]=Cmplx<V>(y[j], zero); });
          dftR<true>(x);
          y[0]=x[0].r;
          static_for<(R0-1)/2>([&](auto m) DUCC0_LAMBDA_INLINE{ y[2*m+1]=x[m+1].r; y[2*m+2]=x[m+1].i; });
          if constexpr (even) y[R0-1]=x[R0/2].r;
          }
        else
          {
          x[0]=Cmplx<V>(y[0], zero);
          static_for<(R0-1)/2>([&](auto m) DUCC0_LAMBDA_INLINE
            { x[m+1]=Cmplx<V>(y[2*m+1], y[2*m+2]); x[R0-1-m]=Cmplx<V>(y[2*m+1], -y[2*m+2]); });
          if constexpr (even) x[R0/2]=Cmplx<V>(y[R0-1], zero);
          dftR<false>(x);
          static_for<R0>([&](auto j) DUCC0_LAMBDA_INLINE{ y[j]=x[j].r; });
          }
        }
      else
        {
        array<V,L> t;  // as in dft_rt; backward: 2*Re and 2*Im of the inputs
        for (size_t j=0; j<h; ++j)
          if constexpr (fwd) { t[j]=y[j+1]+y[R-1-j]; t[h+j]=y[j+1]-y[R-1-j]; }
          else { t[j]=Tfs(2)*y[2*j+1]; t[h+j]=Tfs(2)*y[2*j+2]; }
        const V x0=y[0];
        for (size_t j=0; j<h; ++j) y[0]+=t[j];
        singleton_rt(t, x0, R, cs.data(), [&](size_t k, const V &a, const V &b) DUCC0_LAMBDA_INLINE
          {
          if constexpr (fwd) { y[2*k-1]=a; y[2*k]=-b; }
          else { y[k]=a-b; y[R-k]=a+b; }
          });
        }
      }

    // not inlined, for the same reason as cfftpR::exec_
    template<bool fwd, typename Tfd> DUCC0_NOINLINE Tfd *exec_ (Tfd * DUCC0_RESTRICT cc,
      Tfd * DUCC0_RESTRICT ch, Tfd * /*buf*/, size_t /*nthreads*/) const
      {
      const size_t R=rdx(), so=ido*l1;
      if constexpr (R0==0) MR_assert((R>=3)&&(R&1), "odd radix expected");  // To slice compiler warnings
      // i=0, real values: own loops, SIMD over consecutive k for ido==1
      // (vectors of the widest width that fits, see with_simd_upto)
      size_t k0=0;
      if constexpr (is_same_v<Tfd,Tfs>)
        if (ido==1)  // scalar data, only the real butterflies at i=0
          k0 = with_simd_upto<Tfs,0>(l1, [&](auto t, size_t m) DUCC0_LAMBDA_INLINE
            {
            using V = decltype(t);
            for (size_t k1=0; k1<m; k1+=V::size())
              {
              size_t k = min<size_t>(k1, m-V::size());
              array<V,L> y;
              if constexpr (fwd)
                xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ y[j]=loadu<V>(cc+k+l1*j); });
              else vgather<R0>(cc+R*k, y, R);
              redge<fwd>(y);
              if constexpr (fwd) vscatter<R0>(y, ch+R*k, R);
              else xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ storeu(y[j], ch+k+l1*j); });
              }
            });
      // offset of halfcomplex value p of a transform: 0, ido-1, ido, 3*ido-1, 3*ido, ...
      auto hc = [this](size_t p) DUCC0_LAMBDA_INLINE { return (p&1) ? ido*(p+1)-1 : ido*p; };
      for (size_t k=k0; k<l1; ++k)
        {
        const Tfd *c = cc+ido*k*(fwd ? 1 : R);
        Tfd *o = ch+ido*k*(fwd ? R : 1);
        array<Tfd,L> y;
        xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ y[j]=c[fwd ? so*j : hc(j)]; });
        redge<fwd>(y);
        xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE{ o[fwd ? hc(j) : so*j]=y[j]; });
        }
      if (ido==1) return ch;
      for (size_t k=0; k<l1; ++k)
        {
        // forward: cc[a+ido*(k+l1*j)] -> ch[a+ido*(j+R*k)], backward the other way
        const Tfd * DUCC0_RESTRICT c = cc+ido*k*(fwd ? 1 : R);
        Tfd * DUCC0_RESTRICT o = ch+ido*k*(fwd ? R : 1);
        const size_t nq=(ido-1)/2;  // butterflies at i=2,4,..
        size_t q0=0;
        if constexpr (is_same_v<Tfd,Tfs>)
          q0 = with_simd_upto<Tfs,0>(nq, [&](auto t, size_t m) DUCC0_LAMBDA_INLINE
            {
            constexpr size_t v = decltype(t)::size();
            for (size_t q=0; q<m; q+=v)
              {
              bool last = q+v>m;  // then m==nq
              size_t q1 = last ? m-v : q;
              bfly<fwd,decltype(t),Tfd>(c, o, 2*q1+2, wa.data()+(last ? wtail() : wi(q1,0)));
              }
            });
        for (size_t q=q0; q<nq; ++q) bfly<fwd,Tfd,Tfd>(c, o, 2*q+2, wa.data()+wi(q,0));
        // even R, even ido: real values at i=ido-1, with half-step twiddles
        if constexpr (even)
          if ((ido&1)==0)
            {
            using C = Cmplx<Tfd>;
            const Tfd zero(0);
            array<C,L> x;
            if constexpr (fwd)
              {
              xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE
                { x[j]=twmul<decltype(j)::value,2*R0,true,Tfs>(C(c[ido-1+so*j], zero)); });
              dftR<true>(x);
              xfor<ct(R0/2)>(R/2, [&](auto m) DUCC0_LAMBDA_INLINE{ o[ido-1+ido*2*m]=x[m].r; o[ido*(2*m+1)]=x[m].i; });
              }
            else
              {
              xfor<ct(R0/2)>(R/2, [&](auto m) DUCC0_LAMBDA_INLINE
                { x[m]=C(c[ido-1+ido*2*m], c[ido*(2*m+1)]); x[R-1-m]=C(x[m].r, -x[m].i); });
              dftR<false>(x);
              xfor<R0>(R, [&](auto j) DUCC0_LAMBDA_INLINE
                { o[ido-1+so*j]=twmul<decltype(j)::value,2*R0,false,Tfs>(x[j]).r; });
              }
            }
        }
      return ch;
      }

  public:
    rfftpR(size_t l1_, size_t ido_, const Troots<Tfs> &roots, size_t ip_=R0)
      : l1(l1_), ido(ido_), ip(ip_), wa((((ido-1)/2+vl-1)/vl+1)*(ip-1)*2*vl), cs(R0 ? 0 : ip)
      {
      const size_t R=rdx();
      MR_assert((R0>0) || ((R&1) && (R>=3) && (R<=L)), "bad runtime radix");
      MR_assert((ido&1) || ((R&1)==0), "ido must be odd for odd radices");
      size_t N=R*l1*ido;
      size_t rfct = roots->size()/N;
      MR_assert(roots->size()==N*rfct, "mismatch");
      const size_t nq=(ido-1)/2;
      size_t v=0;  // width of the last vector (see exec_)
      with_simd_upto<Tfs,0>(nq, [&](auto t, size_t) { v=decltype(t)::size(); });
      Tfs *wt = wa.data()+wtail();
      for (size_t q=0; q<nq; ++q)
        for (size_t j=0; j<R-1; ++j)
          {
          auto val = (*roots)[rfct*(j+1)*l1*(q+1)];
          wa[wi(q,j)] = val.r; wa[wi(q,j)+vl] = val.i;
          if (q+v>=nq) { wt[2*vl*j+q+v-nq] = val.r; wt[2*vl*j+q+v-nq+vl] = val.i; }
          }
      for (size_t m=0; m<cs.size(); ++m) cs[m] = (*roots)[rfct*l1*ido*m];
      }

    virtual size_t bufsize() const { return 0; }
    virtual bool needs_copy() const { return true; }
    virtual size_t footprint() const { return wa.size()*sizeof(Tfs)+cs.size()*sizeof(Tcs); }
    virtual string describe() const { return R0 ? to_string(R0) : "dft"+to_string(ip); }

    friend rfftpass_impl<rfftpR<R0,Tfs>,Tfs>;
  };

template <typename Tfs> class rfftpblue: public rfftpass_impl<rfftpblue<Tfs>,Tfs>
  {
  private:
    const size_t l1, ido, ip;
    aligned_array<Tfs> wa;
    const Tcpass<Tfs> cplan;
    size_t bufsz;
    bool need_cpy;

    auto WA(size_t x, size_t i) const
      { return wa[i+x*(ido-1)]; }

    template<bool fwd, typename Tfd> Tfd *exec_
      (Tfd * DUCC0_RESTRICT cc, Tfd * DUCC0_RESTRICT ch,
       Tfd * DUCC0_RESTRICT buf_, size_t nthreads) const
      {
      using Tcd = Cmplx<Tfd>;
      auto buf = reinterpret_cast<Tcd *>(buf_);
      Tcd *cc2 = buf;
      Tcd *ch2 = buf+ip;
      Tcd *subbuf = buf+2*ip;

      if constexpr(fwd)
        {
        auto CC = [cc,this](size_t a, size_t b, size_t c) -> const Tfd&
          { return cc[a+ido*(b+l1*c)]; };
        auto CH = [ch,this](size_t a, size_t b, size_t c) -> Tfd&
          { return ch[a+ido*(b+ip*c)]; };

        // i=0, real input: two transforms x, y at once as x+iy
        size_t k0=0;
        for (; k0+1<l1; k0+=2)
          {
          for (size_t m=0; m<ip; ++m)
            cc2[m] = {CC(0,k0,m),CC(0,k0+1,m)};
          auto res = cplan->exec(cc2, ch2, subbuf, fwd, nthreads);
          CH(0,0,k0) = res[0].r;
          CH(0,0,k0+1) = res[0].i;
          for (size_t m=1; m<=ip/2; ++m)
            {
            auto a=res[m], b=res[ip-m];
            CH(ido-1,2*m-1,k0) = Tfs(0.5)*(a.r+b.r);
            CH(0,2*m,k0) = Tfs(0.5)*(a.i-b.i);
            CH(ido-1,2*m-1,k0+1) = Tfs(0.5)*(a.i+b.i);
            CH(0,2*m,k0+1) = Tfs(0.5)*(b.r-a.r);
            }
          }
        if (k0<l1)  // a single one is left
          {
          for (size_t m=0; m<ip; ++m)
            cc2[m] = {CC(0,k0,m),Tfd(0)};
          auto res = cplan->exec(cc2, ch2, subbuf, fwd, nthreads);
          CH(0,0,k0) = res[0].r;
          for (size_t m=1; m<=ip/2; ++m)
            {
            CH(ido-1,2*m-1,k0)=res[m].r;
            CH(0,2*m,k0)=res[m].i;
            }
          }
        if (ido==1) return ch;
        size_t ipph = (ip+1)/2;
        for (size_t k=0; k<l1; ++k)
          for (size_t i=2, ic=ido-2; i<ido; i+=2, ic-=2)
            {
            // copy in
            cc2[0] = {CC(i-1,k,0),CC(i,k,0)};
            for (size_t m=1; m<ipph; ++m)
              {
              MULPM (cc2[m].r,cc2[m].i,WA(m-1,i-2),WA(m-1,i-1),CC(i-1,k,m),CC(i,k,m));
              MULPM (cc2[ip-m].r,cc2[ip-m].i,WA(ip-m-1,i-2),WA(ip-m-1,i-1),CC(i-1,k,ip-m),CC(i,k,ip-m));
              }
            auto res = cplan->exec(cc2, ch2, subbuf, fwd, nthreads);
            CH(i-1,0,k) = res[0].r;
            CH(i,0,k) = res[0].i;
            for (size_t m=1; m<ipph; ++m)
              {
              CH(i-1,2*m,k) = res[m].r;
              CH(ic-1,2*m-1,k) = res[ip-m].r;
              CH(i  ,2*m,k) = res[m].i;
              CH(ic  ,2*m-1,k) = -res[ip-m].i;
              }
            }
        }
      else
        {
        auto CC = [cc,this](size_t a, size_t b, size_t c) -> Tfd&
          { return cc[a+ido*(b+ip*c)]; };
        auto CH = [ch,this](size_t a, size_t b, size_t c) -> Tfd&
          { return ch[a+ido*(b+l1*c)]; };

        size_t k0=0;
        for (; k0+1<l1; k0+=2)
          {
          cc2[0] = {CC(0,0,k0), CC(0,0,k0+1)};
          for (size_t m=1; m<=ip/2; ++m)
            {
            Tfd xr=CC(ido-1,2*m-1,k0), xi=CC(0,2*m,k0),
                yr=CC(ido-1,2*m-1,k0+1), yi=CC(0,2*m,k0+1);
            cc2[m] = {xr-yi, xi+yr};
            cc2[ip-m] = {xr+yi, yr-xi};
            }
          auto res = cplan->exec(cc2, ch2, subbuf, fwd, nthreads);
          for (size_t m=0; m<ip; ++m)
            { CH(0,k0,m) = res[m].r; CH(0,k0+1,m) = res[m].i; }
          }
        if (k0<l1)
          {
          cc2[0] = {CC(0,0,k0), Tfd(0)};
          for (size_t m=1; m<=ip/2; ++m)
            {
            cc2[m] = {CC(ido-1,2*m-1,k0),CC(0,2*m,k0)};
            cc2[ip-m] = {CC(ido-1,2*m-1,k0),-CC(0,2*m,k0)};
            }
          auto res = cplan->exec(cc2, ch2, subbuf, fwd, nthreads);
          for (size_t m=0; m<ip; ++m)
            CH(0,k0,m) = res[m].r;
          }
        if (ido==1) return ch;
        for (size_t k=0; k<l1; ++k)
          for (size_t i=2, ic=ido-2; i<ido; i+=2, ic-=2)
            {
            // copy in
            cc2[0] = {CC(i-1,0,k),CC(i,0,k)};
            for (size_t m=1; m<=ip/2; ++m)
              {
              cc2[m] = {CC(i-1,2*m,k),CC(i,2*m,k)};
              cc2[ip-m] = {CC(ic-1,2*m-1,k),-CC(ic,2*m-1,k)};
              }
            auto res = cplan->exec(cc2, ch2, subbuf, fwd, nthreads);
            CH(i-1,k,0) = res[0].r;
            CH(i,k,0) = res[0].i;
            for (size_t m=1; m<ip; ++m)
              {
              MULPM(CH(i-1,k,m),CH(i,k,m),WA(m-1,i-2),-WA(m-1,i-1),res[m].r,res[m].i);
              MULPM(CH(i-1,k,ip-m),CH(i,k,ip-m),WA(ip-m-1,i-2),-WA(ip-m-1,i-1),res[ip-m].r,res[ip-m].i);
              }
            }
        }
      return ch;
      }

  public:
    rfftpblue(size_t l1_, size_t ido_, size_t ip_, const Troots<Tfs> &roots,
      bool vectorize=false, size_t nthreads=1)
      : l1(l1_), ido(ido_), ip(ip_), wa((ip-1)*(ido-1)),
        cplan(cfftpass<Tfs>::make_pass(1,1,ip,roots,vectorize,nthreads))
      {
      MR_assert(ip&1, "Bluestein length must be odd");
      MR_assert(ido&1, "ido must be odd");
      size_t N=ip*l1*ido;
      auto rfct = roots->size()/N;
      MR_assert(roots->size()==N*rfct, "mismatch");
      for (size_t j=1; j<ip; ++j)
        for (size_t i=1; i<=(ido-1)/2; ++i)
          {
          auto val = (*roots)[rfct*j*l1*i];
          wa[(j-1)*(ido-1)+2*i-2] = val.r;
          wa[(j-1)*(ido-1)+2*i-1] = val.i;
          }
      }

    virtual string describe() const
      { return describe_passes("rfftpblue("+to_string(ip)+")", vector{cplan}); }
    virtual size_t bufsize() const { return 4*ip + 2*cplan->bufsize(); }
    virtual bool needs_copy() const { return true; }
    virtual size_t footprint() const
      { return wa.size()*sizeof(Tfs) + cplan->footprint(); }

    friend rfftpass_impl<rfftpblue<Tfs>,Tfs>;
  };

template <typename Tfs> class rfft_multipass: public rfftpass_impl<rfft_multipass<Tfs>,Tfs>
  {
  private:
    const size_t l1, ido;
    size_t ip;
    vector<Trpass<Tfs>> passes;
    size_t bufsz;
    bool need_cpy;
    aligned_array<Tfs> wa;

    auto WA(size_t x, size_t i) const
      { return wa[(i-1)*(ip-1)+x]; }

    template<bool fwd, typename Tfd> Tfd *exec_(Tfd *cc, Tfd *ch, Tfd *buf,
      size_t nthreads) const
      {
      if ((l1==1) && (ido==1))
        {
        Tfd *p1=cc, *p2=ch;
        if constexpr (fwd)
          for (auto it=passes.rbegin(); it!=passes.rend(); ++it)
            {
            auto res = (*it)->exec(p1, p2, buf, fwd, nthreads);
            if (res==p2) swap(p1,p2);
            }
        else
          for (const auto &pass: passes)
            {
            auto res = pass->exec(p1, p2, buf, fwd, nthreads);
            if (res==p2) swap(p1,p2);
            }
        return p1;
        }
      else
        MR_fail("not yet supported");
      }

  public:
    rfft_multipass(size_t l1_, size_t ido_, size_t ip_,
      const Troots<Tfs> &roots, bool /*vectorize*/=false)
      : l1(l1_), ido(ido_), ip(ip_), bufsz(0), need_cpy(false),
        wa((ip-1)*(ido-1))
      {
      size_t N=ip*l1*ido;
      auto rfct = roots->size()/N;
      MR_assert(roots->size()==N*rfct, "mismatch");
      for (size_t j=1; j<ip; ++j)
        for (size_t i=1; i<=(ido-1)/2; ++i)
          {
          auto val = (*roots)[rfct*j*l1*i];
          wa[(j-1)*(ido-1)+2*i-2] = val.r;
          wa[(j-1)*(ido-1)+2*i-1] = val.i;
          }

      auto factors = rfftpass<Tfs>::factorize(ip);

      size_t l1l=1;
      for (auto fct: factors)
        {
        passes.push_back(rfftpass<Tfs>::make_pass(l1l, ip/(fct*l1l), fct, roots));
        l1l*=fct;
        }
      for (const auto &pass: passes)
        {
        bufsz = max(bufsz, pass->bufsize());
        need_cpy |= pass->needs_copy();
        }
      if ((l1!=1)||(ido!=1))
        {
        need_cpy=true;
        bufsz += 2*ip;
        }
      }

    virtual string describe() const
      { return describe_passes("rfft_multipass("+to_string(ip)+")", passes); }
    virtual size_t bufsize() const { return bufsz; }
    virtual bool needs_copy() const { return need_cpy; }
    virtual size_t footprint() const
      {
      size_t res = wa.size()*sizeof(Tfs);
      for (const auto &p: passes) res += p->footprint();
      return res;
      }

    friend rfftpass_impl<rfft_multipass<Tfs>,Tfs>;
  };

/* Real transform of even length N via a complex transform of length N/2
   and a pass that combines the outputs k and N/2-k with the twiddles
   tw[k]=exp(-2*pi*i*k/N), k<=N/4. */
template <typename Tfs> class rfftp_complexify: public rfftpass_impl<rfftp_complexify<Tfs>,Tfs>
  {
  private:
    using Tcs = Cmplx<Tfs>;
    static constexpr size_t vl = fft1d_max_simdlen<Tfs>;
    static constexpr bool havesimd = (vl>1) && simd_exists<Tfs,vl>;
    size_t N;
    Tcpass<Tfs> pass;
    aligned_array<Tcs> tw;

    // vl complex values at p, optionally in reversed order
    template<typename V> static Cmplx<V> ldv(const Tcs *p, bool rev)
      {
      auto x = vload<V>(p);
      return rev ? Cmplx<V>(shuf<sh_rev<vl>>(x.r,x.r), shuf<sh_rev<vl>>(x.i,x.i)) : x;
      }
    template<typename V> static void stv(const Cmplx<V> &x, Tcs *p, bool rev)
      { vstore(rev ? Cmplx<V>(shuf<sh_rev<vl>>(x.r,x.r), shuf<sh_rev<vl>>(x.i,x.i)) : x, p); }

    template<bool fwd, typename Tfd> Tfd *exec_ (Tfd * DUCC0_RESTRICT cc,
      Tfd * DUCC0_RESTRICT ch, Tfd * buf, size_t nthreads) const
      {
      using Tcd = Cmplx<Tfd>;
      auto ccc = reinterpret_cast<Tcd *>(cc);
      auto cch = reinterpret_cast<Tcd *>(ch);
      auto cbuf = reinterpret_cast<Tcd *>(buf);
      if constexpr(fwd)
        {
        auto res = pass->exec(ccc, cch, cbuf, true, nthreads);
        auto rres = (res==ccc) ? ch : cc;
        rres[0] = res[0].r+res[0].i;
        size_t i=1, xi=N/2-1;
        if constexpr (is_same_v<Tfd,Tfs> && havesimd)  // vl pairs (i, N/2-i) at a time
          {
          using V = typename simd_select<Tfs,vl>::type;
          for (; i+2*vl<=xi+2; i+=vl, xi-=vl)
            {
            auto a=ldv<V>(res+i, false), b=ldv<V>(res+xi+1-vl, true), t=ldv<V>(tw.data()+i, false);
            V er=a.r+b.r, ei=a.i-b.i, dr=a.i+b.i, di=b.r-a.r;
            V xr=dr*t.r-di*t.i, xi_=dr*t.i+di*t.r;
            stv(Cmplx<V>(Tfs(0.5)*(er+xr), Tfs(0.5)*(ei+xi_)), reinterpret_cast<Tcs *>(rres+2*i-1), false);
            stv(Cmplx<V>(Tfs(0.5)*(er-xr), Tfs(0.5)*(xi_-ei)), reinterpret_cast<Tcs *>(rres+2*(xi+1-vl)-1), true);
            }
          }
        for (; i<=xi; ++i, --xi)
          {
          auto a=res[i], b=res[xi];
          Tfd er=a.r+b.r, ei=a.i-b.i, dr=a.i+b.i, di=b.r-a.r;
          Tfd xr=dr*tw[i].r-di*tw[i].i, xi_=dr*tw[i].i+di*tw[i].r;
          rres[2*i-1] = Tfs(0.5)*(er+xr);
          rres[2*i] = Tfs(0.5)*(ei+xi_);
          rres[2*xi-1] = Tfs(0.5)*(er-xr);
          rres[2*xi] = Tfs(0.5)*(xi_-ei);
          }
        rres[N-1] = res[0].r-res[0].i;
        return rres;
        }
      else
        {
        cch[0] = Tcd(cc[0]+cc[N-1], cc[0]-cc[N-1]);
        size_t i=1, xi=N/2-1;
        if constexpr (is_same_v<Tfd,Tfs> && havesimd)
          {
          using V = typename simd_select<Tfs,vl>::type;
          for (; i+2*vl<=xi+2; i+=vl, xi-=vl)
            {
            auto t1=ldv<V>(reinterpret_cast<const Tcs *>(cc+2*i-1), false),
                 t2=ldv<V>(reinterpret_cast<const Tcs *>(cc+2*(xi+1-vl)-1), true), t=ldv<V>(tw.data()+i, false);
            V er=t1.r+t2.r, ei=t1.i-t2.i, dr=t1.r-t2.r, di=t1.i+t2.i;
            V xr=dr*t.r+di*t.i, xi_=di*t.r-dr*t.i;
            stv(Cmplx<V>(er-xi_, ei+xr), cch+i, false);
            stv(Cmplx<V>(er+xi_, xr-ei), cch+xi+1-vl, true);
            }
          }
        for (; i<=xi; ++i, --xi)
          {
          Tfd t1r=cc[2*i-1], t1i=cc[2*i], t2r=cc[2*xi-1], t2i=-cc[2*xi];
          Tfd er=t1r+t2r, ei=t1i+t2i, dr=t1r-t2r, di=t1i-t2i;
          Tfd xr=dr*tw[i].r+di*tw[i].i, xi_=di*tw[i].r-dr*tw[i].i;  // (t1-t2)*conj(tw)
          cch[i] = Tcd(er-xi_, ei+xr);
          cch[xi] = Tcd(er+xi_, xr-ei);
          }
        auto res = pass->exec(cch, ccc, cbuf, false, nthreads);
        return (res==ccc) ? cc : ch;
        }
      }

    // c2c of length N/2 from a to b (a==b allowed), with scratch space sbuf
    void c2c(const Tcs *a, Tcs *b, Tcs *sbuf, bool fwd, size_t nthreads) const
      {
      const size_t M = N/2;
      auto ch = sbuf+skew(b, sbuf);
      if (pass->exec_oop(a, b, ch, Tfs(1), fwd, nthreads)) return;
      if (a!=b) copy_n(a, M, b);
      auto res = pass->exec(b, ch, ch+M*pass->needs_copy(), fwd, nthreads);
      if (res!=b) copy_n(res, M, b);
      }
    size_t numpy_bufsize() const { return N+pass->bufsize()+2*4096/sizeof(Tcs); }
    /* f(lo, hi) on the pairs (i, N/2-i), lo<=i<hi, for all 1<=i<=N/4. If the
       sub-transform runs on several threads, so do these loops: otherwise the
       threads read their input from the cache of one core (Zen 4, c2r of
       length 2^18 on 8 threads: 1.8x as long). */
    template<typename F> void for_pairs(size_t nthreads, F &&f) const
      {
      const size_t end = N/4+1, nblk = (end-1+vl-1)/vl;  // in blocks of vl pairs
      if ((nthreads==1) || (!pass->threaded())) return f(size_t(1), end);
      execParallel(nblk, nthreads, [&](size_t lo, size_t hi)
        { f(1+lo*vl, min(end, 1+hi*vl)); });
      }

  public:
    /* r2c in numpy layout: the N real inputs are read as N/2 complex numbers,
       transformed into out, and the pairs (i, N/2-i) are combined in place
       there; out has N/2+1 values. conj: the complex conjugate result. */
    virtual bool exec_r2c(const Tfs *in, Tcs *out, Tfs fct, bool conj, size_t nthreads) const
      {
      const size_t M = N/2;
      scratch_space<Tcs> sbuf(numpy_bufsize());
      c2c(reinterpret_cast<const Tcs *>(in), out, sbuf.data(), true, nthreads);
      const Tfs f=Tfs(0.5)*fct, fs=conj ? -f : f;
      auto r0 = out[0];
      out[0] = Tcs((r0.r+r0.i)*fct, 0);
      out[M] = Tcs((r0.r-r0.i)*fct, 0);
      for_pairs(nthreads, [&](size_t i, size_t hi)
        {
        if constexpr (havesimd)  // vl pairs at a time; both loaded before either is stored
          {
          using V = typename simd_select<Tfs,vl>::type;
          for (size_t xi=M-i; (i+vl<=hi) && (i+2*vl<=xi+2); i+=vl, xi-=vl)
            {
            auto a=ldv<V>(out+i, false), b=ldv<V>(out+xi+1-vl, true), t=ldv<V>(tw.data()+i, false);
            V er=a.r+b.r, ei=a.i-b.i, dr=a.i+b.i, di=b.r-a.r;
            V xr=dr*t.r-di*t.i, xi_=dr*t.i+di*t.r;
            stv(Cmplx<V>(f*(er+xr), fs*(ei+xi_)), out+i, false);
            stv(Cmplx<V>(f*(er-xr), fs*(xi_-ei)), out+xi+1-vl, true);
            }
          }
        for (size_t xi=M-i; (i<hi) && (i<=xi); ++i, --xi)
          {
          auto a=out[i], b=out[xi];
          Tfs er=a.r+b.r, ei=a.i-b.i, dr=a.i+b.i, di=b.r-a.r;
          Tfs xr=dr*tw[i].r-di*tw[i].i, xi_=dr*tw[i].i+di*tw[i].r;
          out[i] = Tcs(f*(er+xr), fs*(ei+xi_));
          out[xi] = Tcs(f*(er-xr), fs*(xi_-ei));
          }
        });
      return true;
      }
    /* c2r in numpy layout (N/2+1 complex inputs, of which the imaginary parts
       of the first and last are ignored); conj: of the conjugate input. The
       input is combined into a scratch buffer, then transformed into out. */
    virtual bool exec_c2r(const Tcs *in, Tfs *out, Tfs fct, bool conj, size_t nthreads) const
      {
      const size_t M = N/2;
      scratch_space<Tcs> sbuf(numpy_bufsize());
      Tcs *c = sbuf.data(), *rest = c+M;
      const Tfs s = conj ? Tfs(-1) : Tfs(1);
      c[0] = Tcs(fct*(in[0].r+in[M].r), fct*(in[0].r-in[M].r));
      for_pairs(nthreads, [&](size_t i, size_t hi)
        {
        if constexpr (havesimd)
          {
          using V = typename simd_select<Tfs,vl>::type;
          for (size_t xi=M-i; (i+vl<=hi) && (i+2*vl<=xi+2); i+=vl, xi-=vl)
            {
            auto t1=ldv<V>(in+i, false), t2=ldv<V>(in+xi+1-vl, true), t=ldv<V>(tw.data()+i, false);
            t1.i*=s; t2.i*=s;
            V er=t1.r+t2.r, ei=t1.i-t2.i, dr=t1.r-t2.r, di=t1.i+t2.i;
            V xr=dr*t.r+di*t.i, xi_=di*t.r-dr*t.i;
            stv(Cmplx<V>(fct*(er-xi_), fct*(ei+xr)), c+i, false);
            stv(Cmplx<V>(fct*(er+xi_), fct*(xr-ei)), c+xi+1-vl, true);
            }
          }
        for (size_t xi=M-i; (i<hi) && (i<=xi); ++i, --xi)
          {
          Tfs t1r=in[i].r, t1i=s*in[i].i, t2r=in[xi].r, t2i=-s*in[xi].i;
          Tfs er=t1r+t2r, ei=t1i+t2i, dr=t1r-t2r, di=t1i-t2i;
          Tfs xr=dr*tw[i].r+di*tw[i].i, xi_=di*tw[i].r-dr*tw[i].i;  // (t1-t2)*conj(tw)
          c[i] = Tcs(fct*(er-xi_), fct*(ei+xr));
          c[xi] = Tcs(fct*(er+xi_), fct*(xr-ei));
          }
        });
      c2c(c, reinterpret_cast<Tcs *>(out), rest, false, nthreads);
      return true;
      }

    rfftp_complexify(size_t N_, const Troots<Tfs> &roots, bool vectorize=false,
      size_t nthreads=1)
      : N(N_), pass(cfftpass<Tfs>::make_pass(N/2, vectorize, nthreads)), tw(N/4+1)
      {
      size_t rfct = roots->size()/N;
      MR_assert(roots->size()==N*rfct, "mismatch");
      MR_assert((N&1)==0, "N must be even");
      for (size_t i=0; i<tw.size(); ++i)
        tw[i] = (*roots)[rfct*i].conj();
      }

    virtual bool rowwise() const { return pass->rowwise(); }
    virtual string describe() const
      { return describe_passes("rfftp_complexify("+to_string(N)+")", vector{pass}); }
    virtual size_t bufsize() const { return 2*pass->bufsize(); }
    virtual bool needs_copy() const { return true; }
    virtual size_t footprint() const
      { return pass->footprint() + tw.size()*sizeof(Tcs); }

    friend rfftpass_impl<rfftp_complexify<Tfs>,Tfs>;
  };

} // unnamed namespace

template<typename Tfs> Trpass<Tfs> rfftpass<Tfs>::make_pass(size_t l1,
  size_t ido, size_t ip, const Troots<Tfs> &roots, bool vectorize, size_t nthreads)
  {
  MR_assert(ip>=1, "no zero-sized FFTs");
  auto factors=rfftpass<Tfs>::factorize(ip);
  if ((l1==1) && (ido==1) && ((ip&1)==0))  // a single transform of even length
    {
    /* via the complex transform of half the length (rfftp_complexify), which
       gets the complex plans (SoA, four steps, threads): with vectorize from
       4 SIMD widths on (measured: slower below), otherwise if it is long or
       has factors above 5 */
    if (vectorize ? (ip>=4*fft1d_max_simdlen<Tfs>)
                  : ((ip>1000) && ((ip>10000) || (*max_element(factors.begin(), factors.end())>5))))
      return make_shared<rfftp_complexify<Tfs>>(ip, roots, vectorize, nthreads);
    }

  if (ip==1) return make_shared<rfftp1<Tfs>>();
  if (factors.size()>1)  // several factors: one pass each
    return make_shared<rfft_multipass<Tfs>>(l1, ido, ip, roots, vectorize);
  switch(ip)  // a prime or a codelet radix
    {
    case  2: return make_shared<rfftpR< 2,Tfs>>(l1, ido, roots);
    case  3: return make_shared<rfftpR< 3,Tfs>>(l1, ido, roots);
    case  4: return make_shared<rfftpR< 4,Tfs>>(l1, ido, roots);
    case  5: return make_shared<rfftpR< 5,Tfs>>(l1, ido, roots);
#ifndef DUCC0_COMPACT_FFT
    case  7: return make_shared<rfftpR< 7,Tfs>>(l1, ido, roots);
    case  9: return make_shared<rfftpR< 9,Tfs>>(l1, ido, roots);
    case 11: return make_shared<rfftpR<11,Tfs>>(l1, ido, roots);
    case 13: return make_shared<rfftpR<13,Tfs>>(l1, ido, roots);
#endif
    }
  // other primes: the generic pass, or a convolution (via a complex plan)
  if (ip<=generic_max)
    return make_shared<rfftpR<0,Tfs>>(l1, ido, roots, ip);
  return make_shared<rfftpblue<Tfs>>(l1, ido, ip, roots, vectorize, nthreads);
  }

}}

#endif
