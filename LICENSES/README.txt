License inventory
=================

SciPy's own license is ../LICENSE.txt. The explicit project.license-files list
in pyproject.toml is the inventory for distribution metadata. In a wheel these
files are under scipy-<version>.dist-info/licenses/, retaining their paths
relative to the source root. Paths below are relative to that root, not to this
README. Original source notices are retained as well.

The aggregate SPDX expression describes a wheel built from the sources. The
inventory includes all bundled dependencies even when a build uses a system
library instead. NumPy, pybind11 and Pythran notices are included in both sdists
and wheels because their code can be incorporated into compiled extensions.
Release wheels can bundle additional libraries (such as OpenBLAS and compiler
runtimes); scipy/scipy-release maintains the notices for those libraries.

Extracted and build-dependency notices
--------------------------------------

LICENSES/LICENSE_cctbx.txt
  scipy/io/_fast_matrix_market/src/pystreambuf.h (pystreambuf, derived from cctbx).
  Copied from the original license text in that header, including its additional
  enhancements clause.

LICENSES/LICENSE_getLebedevSphere.txt
  scipy/integrate/_lebedev.py; Robert Parrish's getLebedevSphere (BSD-2-Clause).

LICENSES/LICENSE_LAPJVS.txt
  scipy/sparse/csgraph/_matching.pyx; LAPJVsp / LAP_sparse, by A. Volgenant.
  Distributed under BSD-3-Clause with permission from University of Amsterdam.

LICENSES/LICENSE_L-BFGS-B.txt
  scipy/optimize/src/lbfgsb.c and lbfgsb.h, translated from L-BFGS-B 3.0.
  The license was taken from the upstream 3.0 distribution at
  https://users.iems.northwestern.edu/~nocedal/lbfgsb.html. Its explanatory text
  and placeholders are upstream content; only whitespace has been normalized.

LICENSES/LICENSE_L-BFGS-B_python_wrapper.txt
  scipy/optimize/_lbfgsb_py.py; David M. Cooke's Python wrapper (MIT).

LICENSES/LICENSE_Chebfun.txt
  scipy/interpolate/_bary_rational.py and tests/test_bary_rational.py.
  Copied from the Chebfun notice in _bary_rational.py (BSD-3-Clause).

LICENSES/LICENSE_NumPy.txt
  Code copied from NumPy, including scipy/stats/libnpyrandom, and code from
  NumPy headers/static libraries incorporated into compiled extensions.

LICENSES/LICENSE_pybind11.txt
  Code from pybind11 headers incorporated into compiled extensions.

LICENSES/LICENSE_Pythran.txt
  Code from Pythran headers incorporated into compiled extensions.

LICENSES/LICENSE_mdspan.txt
  subprojects/xsf/include/xsf/third_party/kokkos/mdspan.hpp.
  Kokkos v. 4.0; Copyright (2022) National Technology & Engineering Solutions
  of Sandia, LLC (NTESS). Under Contract DE-NA0003525 with NTESS, the U.S.
  Government retains certain rights in this software.
  Apache-2.0 WITH LLVM-exception. Full license copied from kokkos/mdspan's
  LICENSE (blob 0469c32fbf506456ffe5e0387b141116adf079fe):
  https://github.com/kokkos/mdspan/blob/stable/LICENSE

  SciPy initially used an mdspan implementation written from scratch in
  https://github.com/scipy/scipy/pull/20320. It was replaced by Kokkos mdspan
  in June 2024 in https://github.com/scipy/scipy/pull/20862, after the licensing
  discussion in https://github.com/scipy/scipy/issues/20396 was resolved.

  That discussion concluded that the LLVM runtime exception addresses the
  GPLv2 compatibility concern for binary artifacts. For source distributions,
  the review found no incompatibility with SciPy's BSD licensing: including
  the bundled component's license notice suffices, without relicensing SciPy.
  The resolution permits Apache-2.0 WITH LLVM-exception header-only code;
  the policy against plain Apache-2.0 code in SciPy itself was unchanged.
  The final rationale and resolution are recorded at:
  https://github.com/scipy/scipy/issues/20396#issuecomment-2086443928

Notices retained with bundled code
----------------------------------

Component                         Source location / license file

uarray (BSD-3-Clause)             scipy/_lib/_uarray/LICENSE
packaging.version (BSD-3-Clause)  scipy/_external/packaging_version/src/LICENSE.BSD
pyduccfft (BSD-3-Clause)          scipy/fft/_duccfft/LICENSE.md
DOP integrators (BSD-3-Clause)    scipy/integrate/src/LICENSE_DOP
fast_matrix_market                scipy/io/_fast_matrix_market/LICENSE.txt
  (BSD-2-Clause)
fast_float (MIT)                  scipy/io/_fast_matrix_market/fast_matrix_market/
                                    dependencies/fast_float/LICENSE-MIT
ryu (BSL-1.0)                     scipy/io/_fast_matrix_market/fast_matrix_market/
                                    dependencies/ryu/LICENSE-Boost
DIRECT (MIT)                      scipy/optimize/_direct/COPYING
TNC (MIT)                         scipy/optimize/tnc/LICENSE
ndimage (BSD-3-Clause)            scipy/ndimage/LICENSE.txt
SuperLU (BSD-3-Clause)            scipy/sparse/linalg/_dsolve/SuperLU/License.txt
ARNAUD / ARPACK (BSD-3-Clause)    scipy/sparse/linalg/_eigen/arpack/arnaud/LICENSE
                                    and ARPACK_LICENSE.txt in that directory
PROPACK (BSD-3-Clause)            scipy/sparse/linalg/_propack/PROPACK/LICENSE
                                    and PROPACK_LICENSE.txt in that directory
Biasedurn (BSD-3-Clause)          scipy/stats/biasedurn/license.txt
array-api-compat (MIT)            subprojects/array_api_compat/LICENSE
array-api-extra (MIT)             subprojects/array_api_extra/LICENSE
biteopt (MIT)                     subprojects/biteopt/biteopt/LICENSE
Boost.Math (BSL-1.0)              subprojects/boost_math/math/LICENSE
COBYQA (BSD-3-Clause)             subprojects/cobyqa/LICENSE
ducc0 (BSD-3-Clause)              subprojects/duccfft/LICENSE.md
HiGHS (MIT)                       subprojects/highs/LICENSE.txt
  filereaderlp (MIT)              subprojects/highs/extern/filereaderlp/LICENSE
  pdqsort (Zlib)                  subprojects/highs/extern/pdqsort/license.txt
  Boost code (BSL-1.0)            subprojects/highs/extern/LICENCE_1_0.txt
PRIMA (BSD-3-Clause)              subprojects/pyprima/pyprima/LICENCE.txt
UNU.RAN (BSD-3-Clause)            subprojects/unuran/license.txt
Qhull (Qhull)                     subprojects/qhull_r/libqhull_r/COPYING.txt
                                    and scipy/spatial/COPYING_QHULL.txt
  Modification notices             scipy/spatial/qhull_misc_README.txt covers
                                    qhull_misc.c and the backported fix in
                                    subprojects/qhull_r/libqhull_r/poly2_r.c
xsf                               subprojects/xsf/LICENSE and LICENSES_bundled.txt
  Includes Cephes (BSD-3-Clause), Faddeeva (MIT), qd (BSD-3-Clause-LBNL), and
  mdspan (Apache-2.0 WITH LLVM-exception; complete text listed above).

Source-only tools and documentation
-----------------------------------

These are retained in the repository and sdist but are not installed with SciPy
and do not contribute to the wheel's license expression or license-file list:

- Tempita (MIT): tools/building/tempita/LICENSE.txt
- loky (BSD-3-Clause), used by .spin/cmds.py: .spin/LICENSE_loky.txt
- scipy-mathjax (Apache-2.0): doc/source/_static/scipy-mathjax/LICENSE
- AMPGO benchmark functions (MIT): benchmarks/benchmarks/go_benchmark_functions;
  forked from https://code.google.com/archive/p/ampgo
- ninjatracing (Apache-2.0): the notice in tools/building/ninjatracing.py

This inventory records known bundled components. A broader audit of historical
copyright headers is separate work.
