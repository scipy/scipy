/*
Copyright (C) 2026 Max-Planck-Society
Author: Martin Reinecke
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

#ifndef DUCC0_CPP17_COMPAT_H
#define DUCC0_CPP17_COMPAT_H

#if (__cplusplus<202002L)  // enable compatibility mode

#define DUCC0_CPP17_MODE
#define DUCC0_CONSTEVAL constexpr

#include <cstddef>
#include <limits>
#include <type_traits>
#include <array>
#include <atomic>
#include <mutex>
#include <condition_variable>
#include "ducc0/infra/useful_macros.h"

namespace DUCC0_NAMESPACE {

// replacements for std::type_identity and std::countr_zero (C++20)
template<typename T> struct type_identity { using type = T; };
template<typename T> using type_identity_t = typename type_identity<T>::type;
template<typename I> constexpr int countr_zero(I arg)
  {
  int res=0;
  for (; (arg!=0) && ((arg&1)==0); arg>>=1) ++res;
  return (arg==0) ? int(sizeof(I)*8) : res;
  }

inline constexpr size_t dynamic_extent = std::numeric_limits<size_t>::max();
template<class T, size_t Extent=dynamic_extent> class span
  {
  public:
    using element_type = T;
    using value_type = std::remove_cv_t<T>;
    using size_type = size_t;
    using pointer = T*;
    using iterator = T*;
    using reference = T&;
  private:
    pointer data_;
    size_t size_;
  public:
    template<typename R> constexpr span(R&& r)
      : data_(r.data()), size_(r.size()) {}
    template<typename U, size_t N> constexpr span(std::array<U,N> &arr) noexcept
      : data_(arr.data()), size_(arr.size()) {}
    template<typename U, size_t N> constexpr span(const std::array<U,N> &arr) noexcept
      : data_(arr.data()), size_(arr.size()) {}
    constexpr iterator begin() const noexcept { return data_; }
    constexpr iterator end() const noexcept
      {
      if constexpr(Extent==dynamic_extent)
        return data_+size_;
      else
        return data_+Extent;
      }
    constexpr pointer data() const noexcept { return data_; }
    constexpr reference operator[]( size_type idx) const
      { return data()[idx]; }
    constexpr size_type size() const noexcept
      {
      if constexpr(Extent==dynamic_extent)
        return size_;
      else
        return Extent;
      }
  };

class latch
  {
  private:
    std::atomic<size_t> num_left_;
    std::mutex mut_;
    std::condition_variable completed_;
    using lock_t = std::unique_lock<std::mutex>;

  public:
    explicit latch(size_t n): num_left_(n) {}

    void count_down()
      {
      lock_t lock(mut_);
      if (--num_left_)
        return;
      completed_.notify_all();
      }

    void wait()
      {
      lock_t lock(mut_);
      completed_.wait(lock, [this]{ return is_ready(); });
      }
    bool is_ready() { return num_left_ == 0; }
  };

}

#else

#include <bit>
#include <type_traits>
#include <span>
#include <latch>

#define DUCC0_CONSTEVAL consteval

#endif


#endif
