/*! \file ducc0/infra/system.cc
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

#include "ducc0/infra/system.h"
#include <algorithm>
#include <fstream>
#include <sstream>
#include <string>
#if defined(__APPLE__)
#include <sys/sysctl.h>
#elif defined(__unix__)
#include <unistd.h>
#endif
#ifdef __GLIBC__
#include <malloc.h>
#include <string.h>
#include <unistd.h>
#endif

namespace DUCC0_NAMESPACE {

namespace detail_system {

#ifdef __GLIBC__
bool preallocate_memory(double gbytes)
  {
  mallopt(M_MMAP_MAX, 0);  // never do mmap() for memory allocation
  mallopt(M_TRIM_THRESHOLD, -1);  // never give memory back to OS
  auto nbytes = size_t(1e9*gbytes);
  void *blob = malloc(nbytes);
  if (blob==nullptr) return false;
  memset(blob, 42, nbytes);
  // this is just to confuse the compiler sufficiently that it does not
  // eliminate all the memory operations ...
  double sum=0;
  for (size_t iblock=0; iblock<nbytes; iblock+=4096)
    sum +=((char *)blob)[iblock];
  sleep(int(sum*1e-300));
  free(blob);
  return true;
  }

bool set_heap_trim_limit(double gbytes)
  {
  auto nbytes = size_t(1e9*gbytes);
  mallopt(M_MMAP_THRESHOLD, nbytes);  // never do mmap() on smaller allocations
  mallopt(M_TRIM_THRESHOLD, nbytes);
  return true;
  }
#else
bool preallocate_memory(double /*gbytes*/)
  { return false; }
bool set_heap_trim_limit(double /*gbytes*/)
  { return false; }
#endif

const CacheInfo &cache_info()
  {
  static const CacheInfo info = []
    {
    CacheInfo res{0, 0, 0};
#if defined(__APPLE__)
    auto get = [](const char *name) -> size_t
      { size_t v=0, len=sizeof(v); return sysctlbyname(name, &v, &len, nullptr, 0)==0 ? v : 0; };
    // perflevel0: the performance cores of Apple M; the others for Intel Macs
    res.l1 = get("hw.perflevel0.l1dcachesize");
    if (res.l1==0) res.l1 = get("hw.l1dcachesize");
    res.l2 = get("hw.perflevel0.l2cachesize");
    if (res.l2==0) res.l2 = get("hw.l2cachesize");
    res.llc = std::max(get("hw.l3cachesize"), res.l2);  // Apple M: no L3, the L2 is shared
    res.l2 /= std::max<size_t>(1, get("hw.perflevel0.cpusperl2"));
#elif defined(__linux__)
    try
      {
      auto rd = [](const std::string &name)
        { std::ifstream f(name); std::string v; std::getline(f, v); return v; };
      auto ncpus = [](const std::string &list)  // number of CPUs in e.g. "0-3,8"
        {
        size_t n=0;
        std::istringstream s(list);
        for (std::string t; std::getline(s, t, ',');)
          {
          auto p = t.find('-');
          n += (p==std::string::npos) ? 1 : std::stoul(t.substr(p+1))-std::stoul(t.substr(0,p))+1;
          }
        return n;
        };
      const std::string cpu0 = "/sys/devices/system/cpu/cpu0/";
      size_t smt = std::max<size_t>(1, ncpus(rd(cpu0+"topology/thread_siblings_list")));
      for (size_t i=0; i<16; ++i)
        {
        std::string d = cpu0+"cache/index"+std::to_string(i)+"/", type=rd(d+"type");
        if (type.empty()) break;
        if (type=="Instruction") continue;
        std::string sz = rd(d+"size");  // e.g. "32K"
        size_t lev = std::stoul(rd(d+"level")),
               bytes = std::stoul(sz) * ((sz.back()=='K') ? 1024 : (sz.back()=='M') ? 1024*1024 : 1),
               cores = std::max<size_t>(1, ncpus(rd(d+"shared_cpu_list"))/smt);
        if (lev==1) res.l1 = bytes;
        if (lev==2) res.l2 = bytes/cores;
        if (lev>=2) res.llc = std::max(res.llc, bytes);
        }
      }
    catch (...) { res = {0, 0, 0}; }
#if defined(_SC_LEVEL1_DCACHE_SIZE)
    auto sc = [](int name) { return size_t(std::max<long>(0, sysconf(name))); };
    if (res.l1==0) res.l1 = sc(_SC_LEVEL1_DCACHE_SIZE);
    if (res.l2==0) res.l2 = sc(_SC_LEVEL2_CACHE_SIZE);
    if (res.llc==0) res.llc = std::max(sc(_SC_LEVEL3_CACHE_SIZE), res.l2);
#endif
#endif
    // where the OS says nothing: the values of a Zen 4 core
    if (res.l1==0) res.l1 = size_t(32)<<10;
    if (res.l2==0) res.l2 = size_t(1)<<20;
    if (res.llc==0) res.llc = std::max(size_t(16)<<20, res.l2);
    return res;
    }();
  return info;
  }

}

}
