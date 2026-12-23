#!/usr/bin/env python

import pytraj as pt
from utils import fn
from pytraj.testing import aa_eq


class TestVolume:
    def test_volume(self):
        traj = pt.iterload(fn('tz2.ortho.nc'), fn('tz2.ortho.parm7'))
        state = pt.load_cpptraj_state('''
        volume''', traj)
        state.run()

        vol = pt.volume(traj)
        aa_eq(state.data[-1], vol)
