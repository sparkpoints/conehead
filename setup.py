from setuptools import setup, Extension
from Cython.Build import cythonize
import numpy as np
import os
import sys

os.environ["CFLAGS"] = "-O3"

extra_compile_args = []
extra_link_args = []
include_dirs = [np.get_include()]
library_dirs = []

if sys.platform == 'darwin':
    # macOS Apple Clang support for OpenMP via libomp
    extra_compile_args = ['-Xpreprocessor', '-fopenmp']
    extra_link_args = ['-lomp']
    include_dirs.append('/usr/local/opt/libomp/include')
    library_dirs.append('/usr/local/opt/libomp/lib')
else:
    extra_compile_args = ['-fopenmp']
    extra_link_args = ['-fopenmp']

ext_modules = [
    Extension(
        "conehead",
        ["conehead/*.pyx"],
        extra_compile_args=extra_compile_args,
        extra_link_args=extra_link_args,
        include_dirs=include_dirs,
        library_dirs=library_dirs,
    )   
]

setup(
    name="Conehead",
    ext_modules=cythonize(ext_modules), 
    include_dirs=[np.get_include()]
)
