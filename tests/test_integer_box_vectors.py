import numpy as np

from mdtraj.utils.unitcell import box_vectors_to_lengths_and_angles


def test_integer_box_lengths_and_angles():
    vectors = np.array([[200, 0, 0], [200, 200, 0], [0, 0, 300]], dtype=np.int16)
    result = box_vectors_to_lengths_and_angles(*vectors)
    np.testing.assert_allclose(result, [200, 200 * np.sqrt(2), 300, 90, 90, 45])
