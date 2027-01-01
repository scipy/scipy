_ufuncs_pxi_pxd_sources = [
  fs.copyfile('__init__.py'),
  fs.copyfile('_cdflib_wrappers.pxd'),
  fs.copyfile('_complexstuff.pxd'),
  fs.copyfile('_ellip_harm.pxd'),
  fs.copyfile('_ellip_harm_2.pxd'),
  fs.copyfile('_legacy.pxd'),
  fs.copyfile('sf_error.pxd'),
  fs.copyfile('_ufuncs_extra_code.pxi'),
  fs.copyfile('_ufuncs_extra_code_common.pxi'),
]

# Compile the wrappers once and link them statically into both extensions.
# Keep sf_error.cc separate so each extension retains its own error state.
cython_special_wrappers_lib = static_library('cython_special_wrappers',
  ['cython_special_wrappers.cpp', 'dd_real_wrappers.cpp'],
  cpp_args: ['-DBOOST_MATH_STANDALONE=1', '-DSP_SPECFUN_ERROR', _cpp_Wno_array_bounds],
  include_directories: ['..', '../_lib', '../_build_utils/src'],
  dependencies: [boost_math_dep, xsf_dep, np_dep, lapack_dep, py3_dep],
  gnu_symbol_visibility: 'inlineshidden',
)

ufuncs_cxx_sources = [
  'sf_error.cc',
]

cdflib_lib = static_library('cdflib',
  'cdflib.c',
  include_directories: ['../_lib', '../_build_utils/src'],
  gnu_symbol_visibility: 'hidden',
)

ufuncs_cpp_args = ['-DSP_SPECFUN_ERROR']

# GCC 15 emits false-positive array-bounds warnings in Boost's
# set_crossover_locations. Suppress them for targets using boost_special_functions.h.
# See https://gcc.gnu.org/bugzilla/show_bug.cgi?id=123031.
py3.extension_module('_special_ufuncs',
  ['_special_ufuncs.cpp', '_special_ufuncs_docs.cpp', 'sf_error.cc'],
  include_directories: ['..', '../_lib', '../_build_utils/src'],
  dependencies: [boost_math_dep, xsf_dep, np_dep, lapack_dep],
  link_args: version_link_args,
  cpp_args: ['-DBOOST_MATH_STANDALONE=1', _cpp_Wno_array_bounds] + ufuncs_cpp_args,
  install: true,
  subdir: 'scipy/special',
)

py3.extension_module('_gufuncs',
  ['_gufuncs.cpp', '_gufuncs_docs.cpp', 'sf_error.cc'],
  include_directories: ['..', '../_lib', '../_build_utils/src'],
  dependencies: [xsf_dep, np_dep],
  link_args: version_link_args,
  cpp_args: ufuncs_cpp_args,
  install: true,
  subdir: 'scipy/special',
)

py3.extension_module('_specfun',
  [cython_gen_cpp.process('_specfun.pyx')],
  dependencies: [xsf_dep, np_dep],
  link_args: version_link_args,
  install: true,
  subdir: 'scipy/special'
)

_generate_pyx = find_program('_generate_pyx.py')
cython_special = custom_target('cython_special',
  output: [
    '_ufuncs.pyx',
    '_ufuncs_defs.h',
    '_ufuncs_cxx.pyx',
    '_ufuncs_cxx.pxd',
    '_ufuncs_cxx_defs.h'
  ],
  input: ['_generate_pyx.py', 'functions.json', '_add_newdocs.py'],
  command: [_generate_pyx, '-o', '@OUTDIR@'],
  install: false,
)

cython_special_pxd = fs.copyfile('cython_special.pxd')
_cython_tree += fs.copyfile('__init__.pxd')

# pyx -> c, pyx -> cpp generators, depending on copied pxi, pxd files.
uf_cython_gen = generator(cython,
  arguments : cython_args,
  output : '@BASENAME@.c',
  depfile : '@BASENAME@.c.dep',
  depends : [_cython_tree, _ufuncs_pxi_pxd_sources, cython_special_pxd, cython_special[0],
             cython_lapack_pxd])

uf_cython_gen_cpp = generator(cython,
  arguments : cython_cplus_args,
  output : '@BASENAME@.cpp',
  depfile : '@BASENAME@.cpp.dep',
  depends : [_cython_tree, _ufuncs_pxi_pxd_sources, cython_special_pxd, cython_special[0],
             cython_lapack_pxd])

py3.extension_module('_ufuncs',
  [
    'sf_error.cc',
    uf_cython_gen.process(cython_special[0]),  # _ufuncs.pyx
  ],
  c_args: [cython_c_args, Wno_maybe_uninitialized],
  cpp_args: ['-DBOOST_MATH_STANDALONE=1', '-DSP_SPECFUN_ERROR', _cpp_Wno_array_bounds],
  include_directories: ['..', '../_lib', '../_build_utils/src'],
  dependencies: [
    boost_math_dep,
    xsf_dep,
    np_dep,
    lapack_dep
  ],
  link_args: version_link_args,
  link_with: [cython_special_wrappers_lib, cdflib_lib],
  install: true,
  subdir: 'scipy/special',
)

ufuncs_cxx_cpp_args = [
  cython_cpp_args,
  '-DBOOST_MATH_STANDALONE=1',
  '-DCYTHON_EXTERN_C=extern "C"',
  '-DSP_SPECFUN_ERROR'
]

py3.extension_module('_ufuncs_cxx',
  [ufuncs_cxx_sources,
    uf_cython_gen_cpp.process(cython_special[2]),  # _ufuncs_cxx.pyx
    ],
  cpp_args: ufuncs_cxx_cpp_args,
  include_directories: ['..', '../_lib', '../_build_utils/src'],
  link_args: version_link_args,
  dependencies: [boost_math_dep, xsf_dep, np_dep],
  install: true,
  subdir: 'scipy/special',
)

py3.extension_module('_ellip_harm_2',
  [uf_cython_gen.process('_ellip_harm_2.pyx'), 'sf_error.cc'],
  c_args: [cython_c_args],
  cpp_args: ['-DSP_SPECFUN_ERROR'],
  include_directories: ['..', '../_lib', '../_build_utils/src'],
  link_args: version_link_args,
  dependencies: [xsf_dep, np_dep],
  install: true,
  subdir: 'scipy/special',
)

py3.extension_module('cython_special',
  [
    uf_cython_gen.process('cython_special.pyx'),
    'sf_error.cc'],
  c_args: [cython_c_args, Wno_maybe_uninitialized],
  cpp_args: ['-DBOOST_MATH_STANDALONE=1', '-DSP_SPECFUN_ERROR', _cpp_Wno_array_bounds],
  include_directories: ['..', '../_lib', '../_build_utils/src'],
  link_args: version_link_args,
  dependencies: [boost_math_dep, xsf_dep, np_dep, lapack_dep],
  link_with: [cython_special_wrappers_lib, cdflib_lib],
  install: true,
  subdir: 'scipy/special',
)

npz_files = [
  [
    '_data_boost',
    'tests/data/boost/assoc_legendre_p_ipp/assoc_legendre_p.txt',
    'boost',
    'boost.npz'
  ],
  [
    '_data_gsl',
    'tests/data/gsl/mathieu_ab.txt',
    'gsl',
    'gsl.npz'
  ],
  [
    '_data_local',
    'tests/data/local/ellipkm1.txt',
    'local',
    'local.npz'
  ],
]

foreach npz_file: npz_files
  custom_target(npz_file[0],
    output: npz_file[3],
    input: npz_file[1],
    command: [
      py3, '@CURRENT_SOURCE_DIR@/utils/makenpz.py',
      '--use-timestamp', npz_file[2], '-o', '@OUTDIR@'
    ],
    install: true,
    install_dir: py3.get_install_dir() / 'scipy/special/tests/data',
    install_tag: 'tests',
  )
endforeach


python_sources = [
  '__init__.py',
  '__init__.pxd',
  '_add_newdocs.py',
  '_basic.py',
  '_ellip_harm.py',
  '_fastgl.py',
  '_input_validation.py',
  '_lambertw.py',
  '_logsumexp.py',
  '_mptestutils.py',
  '_multiufuncs.py',
  '_orthogonal.py',
  '_sf_error.py',
  '_spfun_stats.py',
  '_spherical_bessel.py',
  '_support_alternative_backends.py',
  '_support_alternative_backends.pyi',
  '_testutils.py',
  '_ufuncs.pyi',
  'cython_special.pxd',
  'cython_special.pyi',
  '_ufunc_tools.py',
  '_mathieu.py',
  '_polygamma.py'
]

py3.install_sources(
  python_sources,
  subdir: 'scipy/special'
)

subdir('tests')
subdir('_precompute')
