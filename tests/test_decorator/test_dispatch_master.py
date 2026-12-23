#!/usr/bin/env python

import pytraj as pt
from utils import fn
from pytraj.testing import aa_eq
from pytraj import sandbox as sb


class TestSuperDispatch:
    def test_radgyr_dispatch(self):
        traj = pt.iterload(fn('tz2.ortho.nc'), fn('tz2.ortho.parm7'))

        # mask is an array-like
        aa_eq(sb._toy_radgyr(traj, [0, 3]), pt.radgyr(traj, '@1,4'))

        # frame_indices
        aa_eq(
            sb._toy_radgyr(traj, '@CA', frame_indices=[0, 3]),
            pt.radgyr(traj, '@CA')[[0, 3]])

        # frame_indices, mask in kwd
        aa_eq(
            sb._toy_radgyr(traj, mask='@CA', frame_indices=[0, 3]),
            pt.radgyr(traj, '@CA')[[0, 3]])

        # frame iterator
        aa_eq(
            sb._toy_radgyr(traj(0, 3), mask='@CA'),
            pt.radgyr(traj, '@CA')[[0, 1, 2]])
