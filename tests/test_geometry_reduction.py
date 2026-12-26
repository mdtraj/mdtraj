from types import SimpleNamespace

import numpy as np

from mdtraj.geometry.distance import compute_center_of_geometry


def test_geometry_reduction():
    xyz = np.array(
        [[[1e8, 0, 3], [1, 3, 6], [-1e8, 6, 9]], [[3, 1, 0], [0, 2, 3], [6, 3, 0]]],
        dtype=np.float32,
    )
    traj = SimpleNamespace(xyz=xyz, n_frames=2)
    result = compute_center_of_geometry(traj)
    assert result.dtype == np.float64
    np.testing.assert_allclose(result, [[1 / 3, 3, 6], [3, 2, 1]])
