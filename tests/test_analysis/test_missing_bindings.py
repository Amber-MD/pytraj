import numpy as np
import pytest

import pytraj as pt
from pytraj.analysis.c_action.c_action import ActionDict
from pytraj.analysis.c_analysis.analysis_dict import AnalysisDict


@pytest.mark.parametrize('keyword, classname', [
    ('filter', 'Action_FilterByData'),
    ('gfe', 'Action_GridFreeEnergy'),
    ('irspec', 'Action_InfraredSpectrum'),
    ('infraredspec', 'Action_InfraredSpectrum'),
    ('lipidscd', 'Action_LipidOrder'),
    ('mindist', 'Action_MinMaxDist'),
    ('maxdist', 'Action_MinMaxDist'),
    ('runavg', 'Action_RunningAvg'),
    ('runningaverage', 'Action_RunningAvg'),
    ('tordiff', 'Action_ToroidalDiffusion'),
    ('surftension', 'Action_SurfaceTension'),
])
def test_action_keyword(keyword, classname):
    assert type(ActionDict()[keyword]).__name__ == classname


@pytest.mark.parametrize('keyword', [
    'calcdiffusion', 'cphstats', 'evalplateau', 'mdance', 'projectdata', 'slope'
])
def test_new_analysis_is_constructible(keyword):
    AnalysisDict()[keyword].help()


@pytest.mark.parametrize('keyword, reduce', [('mindist', np.min),
                                             ('maxdist', np.max)])
def test_compute_mindist_maxdist(keyword, reduce):
    traj = pt.datafiles.load_tz2()
    data = pt.compute(keyword + ' mask1 :1 mask2 :5 name d', traj)

    xyz = traj.xyz
    first = xyz[:, traj.top.select(':1')][:, :, None]
    second = xyz[:, traj.top.select(':5')][:, None]
    expected = reduce(np.linalg.norm(first - second, axis=-1), axis=(1, 2))

    values, = [v for k, v in data.items() if np.shape(v) == expected.shape
               and np.allclose(v, expected, atol=1e-4)][:1]
    np.testing.assert_allclose(values, expected, atol=1e-4)
