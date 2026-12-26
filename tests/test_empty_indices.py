import numpy as np

from mdtraj.utils.validation import cast_indices


def test_empty_indices():
    indices = cast_indices([])
    assert np.arange(4)[indices].shape == (0,)
    with np.testing.assert_raises(ValueError):
        cast_indices([1.5])
