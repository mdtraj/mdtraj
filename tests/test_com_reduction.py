import numpy as np

import mdtraj as md


def test_center_of_mass_reduction():
    top = md.Topology()
    residue = top.add_residue("HOH", top.add_chain())
    top.add_atom("O", md.element.oxygen, residue)
    top.add_atom("H1", md.element.hydrogen, residue)
    top.add_atom("H2", md.element.hydrogen, residue)
    xyz = np.random.RandomState(42).randn(12000, 3, 3).astype(np.float32)
    traj = md.Trajectory(xyz, top)
    for selection, indices in [(None, [0, 1, 2]), ("element H", [1, 2])]:
        masses = [top.atom(i).element.mass for i in indices]
        expected = np.average(xyz[:, indices].astype(float), axis=1, weights=masses)
        actual = md.compute_center_of_mass(traj, select=selection)
        assert actual.dtype == np.float64
        np.testing.assert_allclose(actual, expected, atol=1e-12)
