import numpy as np
from benchmarks.nanobodybuilder2.metrics import superpose, rmsd


def test_superposition_removes_translation_and_rotation():
    reference=np.array([[0.,0.,0.],[2.,0.,0.],[0.,3.,0.],[0.,0.,4.]])
    rotation=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
    moving=reference@rotation+np.array([10.,-7.,3.])
    r,t=superpose(moving,reference)
    assert np.isclose(np.linalg.det(r),1.)
    assert rmsd(moving@r+t,reference)<1e-12


def test_superposition_does_not_hide_a_mirror_image():
    reference=np.array([[0.,0.,0.],[2.,0.,0.],[0.,3.,0.],[0.,0.,4.]])
    moving=reference*np.array([-1.,1.,1.])
    r,t=superpose(moving,reference)
    assert np.isclose(np.linalg.det(r),1.)
    assert rmsd(moving@r+t,reference)>0.1
