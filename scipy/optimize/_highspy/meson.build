highs_opts = {
    'default_library': 'static',
    'with_pybind11': false,  # We don't want to build and install highspy
    'use_zlib': 'disabled',
    'do_install': false,
}

highs_proj = subproject('highs', default_options: highs_opts)

# Reuse the subproject library so HiGHS is only compiled once.
highs_dep = highs_proj.get_variable('highs_dep')
highspy_cpp = highs_proj.get_variable('highspy_cpp')
highs_conf_file = highs_proj.get_variable('highs_conf_file')

scipy_highspy_dep = [pybind11_dep, highs_dep, thread_dep, atomic_dep]

py3.install_sources(
    ['__init__.py', '_highs_wrapper.py'],
    subdir: 'scipy/optimize/_highspy',
)

py3.extension_module(
    '_core',
    sources: [highspy_cpp, highs_conf_file],
    dependencies: scipy_highspy_dep,
    link_args: version_link_args,
    install: true,
    subdir: 'scipy/optimize/_highspy',
)

py3.extension_module(
    '_highs_options',
    sources: [highs_conf_file, 'highs_options.cpp'],
    dependencies: scipy_highspy_dep,
    link_args: version_link_args,
    install: true,
    subdir: 'scipy/optimize/_highspy',
)
