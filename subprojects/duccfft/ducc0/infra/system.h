/*! \file ducc0/infra/system.h
 *  Queries of system properties (e.g. cache sizes)
 *
 *  \copyright Copyright (C) 2026 Philipp Arras
 *  \copyright Copyright (C) 2026 Max-Planck-Society
 *  \author Philipp Arras
 *  \author Martin Reinecke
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

#ifndef DUCC0_SYSTEM_H
#define DUCC0_SYSTEM_H

#include <cstddef>
#include "ducc0/infra/useful_macros.h"

namespace DUCC0_NAMESPACE {

namespace detail_system {

bool preallocate_memory(double gbytes);
bool set_heap_trim_limit(double gbytes);

/** Data cache sizes in bytes as seen by one core, read once from the OS
    (Linux: sysfs, else sysconf; macOS: sysctl; elsewhere, and for values the
    OS does not report, those of a Zen 4 core: 32 KB, 1 MB, 16 MB).
    \a l2 is the share of one core if several cores share the L2 (Apple M),
    \a llc the total size of the last level (L3, or the L2 if there is none).
    On hybrid CPUs these are the values of one kind of core only: on Linux of
    cpu0 (assuming that this is a performance core on Intel), on macOS of the
    performance cores. We do not tune for other core types (e.g., Intel
    E-cores). */
struct CacheInfo { size_t l1, l2, llc; };
const CacheInfo &cache_info();

} // end of namespace detail_system

using detail_system::preallocate_memory;
using detail_system::set_heap_trim_limit;
using detail_system::CacheInfo;
using detail_system::cache_info;

} // end of namespace DUCC0_NAMESPACE

#endif
