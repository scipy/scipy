project('duccfft', version: '0.43.0')

duccfft_sources = files(
    'ducc0/infra/mav.cc',
    'ducc0/infra/string_utils.cc',
    'ducc0/infra/threading.cc',
    'ducc0/infra/system.cc',
    'ducc0/fft/fft_inst1.cc',
    'ducc0/fft/fft_inst2.cc',
    'ducc0/fft/fft_inst3.cc',
)

duccfft_dep = declare_dependency(
    sources: duccfft_sources,
    include_directories: '.',
)
