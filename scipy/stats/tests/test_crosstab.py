import pytest
import numpy as np
from numpy.testing import assert_array_equal, assert_equal
from scipy._lib._array_api import is_numpy, make_xp_test_case, xp_assert_equal
from scipy.stats.contingency import crosstab


@pytest.mark.parametrize('sparse', [False, True])
def test_crosstab_basic(sparse):
    a = [0, 0, 9, 9, 0, 0, 9]
    b = [2, 1, 3, 1, 2, 3, 3]
    expected_avals = [0, 9]
    expected_bvals = [1, 2, 3]
    expected_count = np.array([[1, 2, 1],
                               [1, 0, 2]])
    (avals, bvals), count = crosstab(a, b, sparse=sparse)
    assert_array_equal(avals, expected_avals)
    assert_array_equal(bvals, expected_bvals)
    if sparse:
        assert_array_equal(count.toarray(), expected_count)
    else:
        assert_array_equal(count, expected_count)


@pytest.mark.parametrize('sparse', [False, True])
def test_crosstab_basic_1d(sparse):
    # Verify that a single input sequence works as expected.
    x = [1, 2, 3, 1, 2, 3, 3]
    expected_xvals = [1, 2, 3]
    expected_count = np.array([2, 2, 3])
    (xvals,), count = crosstab(x, sparse=sparse)
    assert_array_equal(xvals, expected_xvals)
    if sparse:
        assert_array_equal(count.toarray(), expected_count)
    else:
        assert_array_equal(count, expected_count)


@pytest.mark.parametrize('sparse', [False, True])
def test_crosstab_basic_3d(sparse):
    # Verify the function for three input sequences.
    a = 'a'
    b = 'b'
    x = [0, 0, 9, 9, 0, 0, 9, 9]
    y = [a, a, a, a, b, b, b, a]
    z = [1, 2, 3, 1, 2, 3, 3, 1]
    expected_xvals = [0, 9]
    expected_yvals = [a, b]
    expected_zvals = [1, 2, 3]
    expected_count = np.array([[[1, 1, 0],
                                [0, 1, 1]],
                               [[2, 0, 1],
                                [0, 0, 1]]])
    (xvals, yvals, zvals), count = crosstab(x, y, z, sparse=sparse)
    assert_array_equal(xvals, expected_xvals)
    assert_array_equal(yvals, expected_yvals)
    assert_array_equal(zvals, expected_zvals)
    if sparse:
        assert_array_equal(count.toarray(), expected_count)
    else:
        assert_array_equal(count, expected_count)


@pytest.mark.parametrize('sparse', [False, True])
def test_crosstab_levels(sparse):
    a = [0, 0, 9, 9, 0, 0, 9]
    b = [1, 2, 3, 1, 2, 3, 3]
    expected_avals = [0, 9]
    expected_bvals = [0, 1, 2, 3]
    expected_count = np.array([[0, 1, 2, 1],
                               [0, 1, 0, 2]])
    (avals, bvals), count = crosstab(a, b, levels=[None, [0, 1, 2, 3]],
                                     sparse=sparse)
    assert_array_equal(avals, expected_avals)
    assert_array_equal(bvals, expected_bvals)
    if sparse:
        assert_array_equal(count.toarray(), expected_count)
    else:
        assert_array_equal(count, expected_count)


@pytest.mark.parametrize('sparse', [False, True])
def test_crosstab_extra_levels(sparse):
    # The pair of values (-1, 3) will be ignored, because we explicitly
    # request the counted `a` values to be [0, 9].
    a = [0, 0, 9, 9, 0, 0, 9, -1]
    b = [1, 2, 3, 1, 2, 3, 3, 3]
    expected_avals = [0, 9]
    expected_bvals = [0, 1, 2, 3]
    expected_count = np.array([[0, 1, 2, 1],
                               [0, 1, 0, 2]])
    (avals, bvals), count = crosstab(a, b, levels=[[0, 9], [0, 1, 2, 3]],
                                     sparse=sparse)
    assert_array_equal(avals, expected_avals)
    assert_array_equal(bvals, expected_bvals)
    if sparse:
        assert_array_equal(count.toarray(), expected_count)
    else:
        assert_array_equal(count, expected_count)


def test_validation_at_least_one():
    with pytest.raises(TypeError, match='At least one'):
        crosstab()


def test_validation_same_lengths():
    with pytest.raises(ValueError, match='must have the same length'):
        crosstab([1, 2], [1, 2, 3, 4])


def test_validation_len_levels_matches_args():
    with pytest.raises(ValueError, match='number of input sequences'):
        crosstab([0, 1, 1], [8, 8, 9], levels=([0, 1, 2, 3],))


def test_result():
    res = crosstab([0, 1], [1, 2])
    assert_equal((res.elements, res.count), res)


@make_xp_test_case(crosstab)
class TestCrosstabArrayAPI:
    def test_basic_2d(self, xp):
        a = xp.asarray([0, 0, 9, 9, 0, 0, 9])
        b = xp.asarray([2, 1, 3, 1, 2, 3, 3])
        (avals, bvals), count = crosstab(a, b)
        xp_assert_equal(avals, xp.asarray([0, 9], dtype=a.dtype))
        xp_assert_equal(bvals, xp.asarray([1, 2, 3], dtype=b.dtype))
        xp_assert_equal(count, xp.asarray([[1, 2, 1], [1, 0, 2]], dtype=count.dtype))

    def test_basic_1d_and_3d(self, xp):
        x = xp.asarray([1, 2, 3, 1, 2, 3, 3])
        (xvals,), count = crosstab(x)
        xp_assert_equal(xvals, xp.asarray([1, 2, 3], dtype=x.dtype))
        xp_assert_equal(count, xp.asarray([2, 2, 3], dtype=count.dtype))

        x3 = xp.asarray([0, 0, 9, 9, 0, 0, 9, 9])
        y3 = xp.asarray([10, 10, 10, 10, 20, 20, 20, 10])
        z3 = xp.asarray([1, 2, 3, 1, 2, 3, 3, 1])
        (xv, yv, zv), count3 = crosstab(x3, y3, z3)
        xp_assert_equal(xv, xp.asarray([0, 9], dtype=x3.dtype))
        xp_assert_equal(yv, xp.asarray([10, 20], dtype=y3.dtype))
        xp_assert_equal(zv, xp.asarray([1, 2, 3], dtype=z3.dtype))
        expected = xp.asarray([[[1, 1, 0], [0, 1, 1]],
                               [[2, 0, 1], [0, 0, 1]]], dtype=count3.dtype)
        xp_assert_equal(count3, expected)

    def test_levels_and_extra_levels(self, xp):
        a = xp.asarray([0, 0, 9, 9, 0, 0, 9, -1])
        b = xp.asarray([1, 2, 3, 1, 2, 3, 3, 3])
        (av, bv), count = crosstab(
            a, b, levels=[xp.asarray([0, 9]), xp.asarray([0, 1, 2, 3])]
        )
        xp_assert_equal(av, xp.asarray([0, 9], dtype=a.dtype))
        xp_assert_equal(bv, xp.asarray([0, 1, 2, 3], dtype=b.dtype))
        xp_assert_equal(count, xp.asarray([[0, 1, 2, 1], [0, 1, 0, 2]],
                                          dtype=count.dtype))

        # Mixed None and explicit levels
        a2 = xp.asarray([0, 0, 9, 9, 0, 0, 9])
        b2 = xp.asarray([1, 2, 3, 1, 2, 3, 3])
        (av2, bv2), count2 = crosstab(a2, b2, levels=[None, xp.asarray([0, 1, 2, 3])])
        xp_assert_equal(av2, xp.asarray([0, 9], dtype=a2.dtype))
        xp_assert_equal(bv2, xp.asarray([0, 1, 2, 3], dtype=b2.dtype))
        xp_assert_equal(count2, xp.asarray([[0, 1, 2, 1], [0, 1, 0, 2]],
                                           dtype=count2.dtype))

        # float32 input with Python-list int levels & empty levels
        a_f32 = xp.asarray([1.0, 2.0, 1.0], dtype=xp.float32)
        b_i64 = xp.asarray([10, 20, 10])
        (av3, bv3), count3 = crosstab(a_f32, b_i64, levels=[[1, 2], [10, 20]])
        xp_assert_equal(count3, xp.asarray([[2, 0], [0, 1]], dtype=count3.dtype))

        empty_lv = xp.asarray([], dtype=xp.int64)
        (av4, bv4), count4 = crosstab(a2, b2, levels=[empty_lv, None])
        assert av4.shape == (0,)
        assert count4.shape == (0, 3)

        # Duplicate levels match NumPy (last matching index wins)
        dup_a = xp.asarray([1, 2, 1])
        (_, ), dup_count = crosstab(dup_a, levels=[xp.asarray([1, 2, 1])])
        xp_assert_equal(dup_count, xp.asarray([0, 1, 2], dtype=dup_count.dtype))

        # float32 vs large int64 does not false-match via float32 rounding
        f32_edge = xp.asarray([16777216.0], dtype=xp.float32)
        i64_edge = xp.asarray([16777217], dtype=xp.int64)
        (_, ), edge_count = crosstab(f32_edge, levels=[i64_edge])
        xp_assert_equal(edge_count, xp.asarray([0], dtype=edge_count.dtype))

    def test_empty_and_validation(self, xp):
        empty = xp.asarray([], dtype=xp.int64)
        (av, bv), count = crosstab(empty, empty)
        assert av.shape == (0,)
        assert bv.shape == (0,)
        assert count.shape == (0, 0)

        a = xp.asarray([1, 2])
        b = xp.asarray([1, 2, 3])
        with pytest.raises(ValueError, match="same length"):
            crosstab(a, b)
        with pytest.raises(ValueError, match="number of input sequences"):
            crosstab(a, a, levels=(xp.asarray([1, 2]),))
        with pytest.raises(ValueError, match="1-dimensional"):
            crosstab(a, levels=(xp.asarray(1),))
        with pytest.raises(ValueError, match="1-dimensional"):
            crosstab(a, levels=(xp.asarray([[1, 2]]),))
        if not is_numpy(xp):
            with pytest.raises(NotImplementedError, match="sparse"):
                crosstab(a, a, sparse=True)
