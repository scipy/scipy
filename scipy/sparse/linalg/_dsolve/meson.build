superlu_dep = subproject('superlu').get_variable('superlu_dep')

py3.extension_module('_superlu',
  ['_superlumodule.c', '_superlu_utils.c', '_superluobject.c'],
  link_args: version_link_args,
  dependencies: [superlu_dep, blas_dep, np_dep],
  install: true,
  subdir: 'scipy/sparse/linalg/_dsolve'
)

py3.install_sources([
    '__init__.py',
    '_add_newdocs.py',
    'linsolve.py'
  ],
  subdir: 'scipy/sparse/linalg/_dsolve'
)

subdir('tests')
