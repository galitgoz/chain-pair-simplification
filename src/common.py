"""Process settings shared by preprocessing.py and solvers.py: single-threaded
execution, so that runs are deterministic.
"""
import os

for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ.setdefault(_name, '1')
