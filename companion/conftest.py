"""Lets every test import companion/bookdata.py and the chapter packages by name."""
import os
import sys

for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_name, "1")       # one core per program: small matrices gain nothing

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
