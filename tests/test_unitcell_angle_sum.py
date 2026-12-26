import numpy as np

from mdtraj.utils.unitcell import check_valid_unitcell_angles


def test_unitcell_angle_sum():
    angles = np.array([[150, 40, 40], [100, 100, 100]], dtype=np.uint8)
    np.testing.assert_array_equal(check_valid_unitcell_angles(*angles.T), [False, True])
