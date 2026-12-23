from pytraj import *
import pytraj as pt
from utils import fn


class Test:
    def test_0(self):
        traj = pt.iterload(fn('Tc5b.x'), fn('Tc5b.top'))
        f0 = Frame()
        f0.append_xyz(traj[0]._buffer2d)
