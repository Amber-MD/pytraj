#!/usr/bin/env python

import os
import pytest

import pytraj as pt
from pytraj.testing import aa_eq

leapin = """
source leaprc.protein.ff14SB
foo = sequence { ACE ALA NME }
saveamberparm foo foo.arm7 foo.crd
quit
"""

tleap = os.getenv("AMBERHOME", '') + '/bin/tleap'

@pytest.mark.skipif(not os.path.exists(tleap), reason='no tleap found')
def test_leap():
    traj = pt.io.load_leap(leapin)
    assert traj.n_atoms == 22
    assert traj.top.n_residues == 3
