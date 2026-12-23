import pytraj as pt
from utils import fn


class Test:
    def test_0(self):
        # check segmentation fault
        pt.Atom()
