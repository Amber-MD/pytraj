#!/usr/bin/env python

import pytraj as pt
# from pytraj.testing import aa_eq
from pytraj.testing import cpptraj_test_dir


class TestTI:
    def test_ti(self):
        dvdl_fn = cpptraj_test_dir + '/Test_TI/dvdl.dat'
        options = 'nq 9'
        pt.ti(dvdl_fn, options)
