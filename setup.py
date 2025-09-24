from setuptools import setup, Extension

hmm_module = Extension(
    name='_hmm',
    sources=['swig/hmm.i', 'src/hmm.cpp'],
    include_dirs=['src'],
    swig_opts=['-c++', '-Isrc', '-IC:\\Program Files\\swigwin-4.3.1\\Lib'],
    extra_compile_args=['-O3'],
    language='c++',
)

setup(
    name='hmm',
    version='0.1.0',
    description='HMM (Forward & Viterbi) con SWIG',
    ext_modules=[hmm_module],
    py_modules=['hmm'],
)
