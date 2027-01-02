duccfft_args = ['-DDUCC0_COMPACT_FFT', '-DDUCC0_FFT_SCIPY']
# GCC 15 reports a false positive for cfftpR's initialized runtime-radix
# buffer in fft1d_impl.h. GCC 16 no longer emits the warning (see gh-26979).
if cpp.get_id() == 'gcc' and cpp.version().version_compare('>=15', '<16')
  duccfft_args += _cpp_Wno_maybe_uninitialized
endif

fft_deps = []
if is_windows
  if is_mingw
    # mingw-w64 does not implement pthread_pfork, needed by ducc_fft
    # Disable threading completely, because of freezes using threading for
    # mingw-w64 gcc: https://github.com/mreineck/pocketfft/issues/1
    duccfft_args += ['-DDUCC0_NO_LOWLEVEL_THREADING']
  else
    if thread_dep.found()
      # Use native Windows threading for MSVC/Clang. `pthreads` is probably not
      # installed, and native threading is always available. It is not easy to
      # distinguish this better, Meson builtin functionality for that is in
      # progress (see comment on gh-16957).  The ducc FFT sources
      # will include `<threads>` anyway.
      fft_deps += [thread_dep]
    endif
  endif
else
  if thread_dep.found()
    fft_deps += [thread_dep]
  endif
endif

py3.extension_module(
    'pyduccfft',
    # copy for reproducibility with Clang<23.1.0 (fix is llvm/llvm-project#194542)
    fs.copyfile('pyduccfft.cxx'),
    cpp_args: duccfft_args,
    dependencies: [fft_deps, pybind11_dep, duccfft_dep],
    link_args: version_link_args,
    install: true,
    subdir: 'scipy/fft/_duccfft',
)

python_sources = [
  '__init__.py',
  'basic.py',
  'helper.py',
  'realtransforms.py'
]

py3.install_sources(
  python_sources,
  subdir: 'scipy/fft/_duccfft'
)

subdir('tests')
