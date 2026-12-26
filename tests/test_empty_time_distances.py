from types import SimpleNamespace

import numpy as np

from mdtraj.geometry.distance import compute_distances_t


def test_empty_atom_pairs_use_time_pair_count():
    traj = SimpleNamespace(xyz=np.zeros((4, 2, 3), dtype=np.float32), n_atoms=2, n_frames=4)
    pairs = np.empty((0, 2), dtype=np.int32)
    times = np.array([[0, 1], [2, 3]], dtype=np.int32)
    result = compute_distances_t(traj, pairs, times, periodic=False)
    assert result.shape == (2, 0)
    assert result.dtype == np.float32
