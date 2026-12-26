import copy

import numpy as np
import pytest
from numpy.testing import assert_array_equal

from pytest import raises, warns
from scipy._lib._array_api import (
    array_namespace, make_xp_test_case, xp_assert_close, xp_assert_equal, is_numpy
)

from scipy.signal import (
    argrelmax,
    argrelmin,
    argrelextrema,
    peak_prominences,
    peak_widths,
    find_peaks,
    find_peaks_cwt,
)

from scipy.signal._peak_finding import (
    _unpack_condition_args,
    _reduce_condition_args,
    _identify_ridge_lines,
)
from scipy.signal.windows import gaussian
from scipy.signal._peak_finding_utils import _local_maxima_1d, PeakPropertyWarning


def _gen_gaussians(center_locs, sigmas, total_length):
    xdata = np.arange(0, total_length).astype(float)
    out_data = np.zeros(total_length, dtype=float)
    for ind, sigma in enumerate(sigmas):
        tmp = (xdata - center_locs[ind]) / sigma
        out_data += np.exp(-(tmp**2))
    return out_data


def _gen_gaussians_even(sigmas, total_length):
    num_peaks = len(sigmas)
    delta = total_length / (num_peaks + 1)
    center_locs = np.linspace(delta, total_length - delta, num=num_peaks).astype(int)
    out_data = _gen_gaussians(center_locs, sigmas, total_length)
    return out_data, center_locs


def _gen_ridge_line(start_locs, max_locs, length, distances, gaps):
    """
    Generate coordinates for a ridge line.

    Will be a series of coordinates, starting a start_loc (length 2).
    The maximum distance between any adjacent columns will be
    `max_distance`, the max distance between adjacent rows
    will be `map_gap'.

    `max_locs` should be the size of the intended matrix. The
    ending coordinates are guaranteed to be less than `max_locs`,
    although they may not approach `max_locs` at all.
    """

    def keep_bounds(num, max_val):
        out = max(num, 0)
        out = min(out, max_val)
        return out

    gaps = copy.deepcopy(gaps)
    distances = copy.deepcopy(distances)

    locs = np.zeros([length, 2], dtype=int)
    locs[0, :] = start_locs
    total_length = max_locs[0] - start_locs[0] - sum(gaps)
    if total_length < length:
        raise ValueError('Cannot generate ridge line according to constraints')
    dist_int = length / len(distances) - 1
    gap_int = length / len(gaps) - 1
    for ind in range(1, length):
        nextcol = locs[ind - 1, 1]
        nextrow = locs[ind - 1, 0] + 1
        if (ind % dist_int == 0) and (len(distances) > 0):
            nextcol += ((-1)**ind)*distances.pop()
        if (ind % gap_int == 0) and (len(gaps) > 0):
            nextrow += gaps.pop()
        nextrow = keep_bounds(nextrow, max_locs[0])
        nextcol = keep_bounds(nextcol, max_locs[1])
        locs[ind, :] = [nextrow, nextcol]

    return [locs[:, 0], locs[:, 1]]


class TestLocalMaxima1d:

    def test_empty(self):
        """Test with empty signal."""
        x = np.array([], dtype=np.float64)
        for array in _local_maxima_1d(x):
            xp_assert_equal(array, np.array([]), check_dtype=False)
            assert array.base is None

    def test_linear(self):
        """Test with linear signal."""
        x = np.linspace(0, 100)
        for array in _local_maxima_1d(x):
            xp_assert_equal(array, np.array([], dtype=np.intp))
            assert array.base is None

    def test_simple(self):
        """Test with simple signal."""
        x = np.linspace(-10, 10, 50)
        x[2::3] += 1
        expected = np.arange(2, 50, 3, dtype=np.intp)
        for array in _local_maxima_1d(x):
            # For plateaus of size 1, the edges are identical with the
            # midpoints
            xp_assert_equal(array, expected, check_dtype=False)
            assert array.base is None

    def test_flat_maxima(self):
        """Test if flat maxima are detected correctly."""
        x = np.array([-1.3, 0, 1, 0, 2, 2, 0, 3, 3, 3, 2.99, 4, 4, 4, 4, -10,
                      -5, -5, -5, -5, -5, -10])
        midpoints, left_edges, right_edges = _local_maxima_1d(x)
        xp_assert_equal(midpoints, np.array([2, 4, 8, 12, 18]), check_dtype=False)
        xp_assert_equal(left_edges, np.array([2, 4, 7, 11, 16]), check_dtype=False)
        xp_assert_equal(right_edges, np.array([2, 5, 9, 14, 20]), check_dtype=False)

    @pytest.mark.parametrize('x', [
        np.array([1., 0, 2]),
        np.array([3., 3, 0, 4, 4]),
        np.array([5., 5, 5, 0, 6, 6, 6]),
    ])
    def test_signal_edges(self, x):
        """Test if behavior on signal edges is correct."""
        for array in _local_maxima_1d(x):
            xp_assert_equal(array, np.array([], dtype=np.intp))
            assert array.base is None

    def test_exceptions(self):
        """Test input validation and raised exceptions."""
        with raises(ValueError, match="wrong number of dimensions"):
            _local_maxima_1d(np.ones((1, 1)))
        with raises(ValueError, match="expected 'const float64_t'"):
            _local_maxima_1d(np.ones(1, dtype=int))
        with raises(TypeError, match="list"):
            _local_maxima_1d([1., 2.])
        with raises(TypeError, match="'x' must not be None"):
            _local_maxima_1d(None)


class TestRidgeLines:

    def test_empty(self):
        test_matr = np.zeros([20, 100])
        lines = _identify_ridge_lines(test_matr, np.full(20, 2), 1)
        assert len(lines) == 0

    def test_minimal(self):
        test_matr = np.zeros([20, 100])
        test_matr[0, 10] = 1
        lines = _identify_ridge_lines(test_matr, np.full(20, 2), 1)
        assert len(lines) == 1
        for line in lines:
            xp_assert_equal(line[0], np.sort(line[0]))

        test_matr = np.zeros([20, 100])
        test_matr[0:2, 10] = 1
        lines = _identify_ridge_lines(test_matr, np.full(20, 2), 1)
        assert len(lines) == 1
        for line in lines:
            xp_assert_equal(line[0], np.sort(line[0]))

    def test_single_pass(self):
        distances = [0, 1, 2, 5]
        gaps = [0, 1, 2, 0, 1]
        test_matr = np.zeros([20, 50]) + 1e-12
        length = 12
        line = _gen_ridge_line([0, 25], test_matr.shape, length, distances, gaps)
        test_matr[line[0], line[1]] = 1
        max_distances = np.full(20, max(distances))
        identified_lines = _identify_ridge_lines(test_matr,
                                                 max_distances,
                                                 max(gaps) + 1)
        assert len(identified_lines) == 1
        for iline in identified_lines:
            xp_assert_equal(iline[0], np.sort(iline[0]))
        for iline_, line_ in zip(identified_lines[0], line):
            xp_assert_equal(iline_, line_, check_dtype=False)

    def test_single_bigdist(self):
        distances = [0, 1, 2, 5]
        gaps = [0, 1, 2, 4]
        test_matr = np.zeros([20, 50])
        length = 12
        line = _gen_ridge_line([0, 25], test_matr.shape, length, distances, gaps)
        test_matr[line[0], line[1]] = 1
        max_dist = 3
        max_distances = np.full(20, max_dist)
        #This should get 2 lines, since the distance is too large
        identified_lines = _identify_ridge_lines(test_matr,
                                                 max_distances,
                                                 max(gaps) + 1)
        assert len(identified_lines) == 2

        for iline in identified_lines:
            xp_assert_equal(iline[0], np.sort(iline[0]))
            adists = np.diff(iline[1])
            np.testing.assert_array_less(np.abs(adists), max_dist)

            agaps = np.diff(iline[0])
            np.testing.assert_array_less(np.abs(agaps), max(gaps) + 0.1)

    def test_single_biggap(self):
        distances = [0, 1, 2, 5]
        max_gap = 3
        gaps = [0, 4, 2, 1]
        test_matr = np.zeros([20, 50])
        length = 12
        line = _gen_ridge_line([0, 25], test_matr.shape, length, distances, gaps)
        test_matr[line[0], line[1]] = 1
        max_dist = 6
        max_distances = np.full(20, max_dist)
        #This should get 2 lines, since the gap is too large
        identified_lines = _identify_ridge_lines(test_matr, max_distances, max_gap)
        assert len(identified_lines) == 2

        for iline in identified_lines:
            xp_assert_equal(iline[0], np.sort(iline[0]))
            adists = np.diff(iline[1])
            np.testing.assert_array_less(np.abs(adists), max_dist)

            agaps = np.diff(iline[0])
            np.testing.assert_array_less(np.abs(agaps), max(gaps) + 0.1)

    def test_single_biggaps(self):
        distances = [0]
        max_gap = 1
        gaps = [3, 6]
        test_matr = np.zeros([50, 50])
        length = 30
        line = _gen_ridge_line([0, 25], test_matr.shape, length, distances, gaps)
        test_matr[line[0], line[1]] = 1
        max_dist = 1
        max_distances = np.full(50, max_dist)
        #This should get 3 lines, since the gaps are too large
        identified_lines = _identify_ridge_lines(test_matr, max_distances, max_gap)
        assert len(identified_lines) == 3

        for iline in identified_lines:
            xp_assert_equal(iline[0], np.sort(iline[0]))
            adists = np.diff(iline[1])
            np.testing.assert_array_less(np.abs(adists), max_dist)

            agaps = np.diff(iline[0])
            np.testing.assert_array_less(np.abs(agaps), max(gaps) + 0.1)

    def test_sorting(self):
        test_matr = np.zeros([5, 10])
        test_matr[4, 5] = 1.0
        test_matr[3, 4] = 1.0
        test_matr[3, 6] = 1.0
        ridge_lines = _identify_ridge_lines(test_matr, np.full(5, 2), 1)
        for line in ridge_lines:
            xp_assert_equal(line[0], np.sort(line[0]))

        test_matr = np.zeros([5, 10])
        test_matr[0, 3] = 1.0
        test_matr[0, 7] = 1.0
        test_matr[1, 5] = 1.0
        ridge_lines = _identify_ridge_lines(test_matr, np.full(5, 3), 1)
        for line in ridge_lines:
            xp_assert_equal(line[0], np.sort(line[0]))

        test_matr = np.zeros([5, 15])
        test_matr[0, 2] = 1.0
        test_matr[0, 7] = 1.0
        test_matr[0, 12] = 1.0
        test_matr[1, 7] = 1.0
        ridge_lines = _identify_ridge_lines(test_matr, np.full(5, 6), 1)
        for line in ridge_lines:
            xp_assert_equal(line[0], np.sort(line[0]))

        test_matr = np.zeros([6, 12])
        test_matr[5, 5] = 1.0
        test_matr[4, 3] = 1.0
        test_matr[4, 7] = 1.0
        test_matr[3, 5] = 1.0
        test_matr[2, 5] = 1.0
        ridge_lines = _identify_ridge_lines(test_matr, np.full(6, 3), 1)
        for line in ridge_lines:
            xp_assert_equal(line[0], np.sort(line[0]))



class TestArgrel:

    @make_xp_test_case(argrelmin)
    def test_empty(self, xp):
        # Regression test for gh-2832.
        # When there are no relative extrema, make sure that
        # the number of empty arrays returned matches the
        # dimension of the input.

        empty_array = xp.asarray([], dtype=xp.int64)

        z1 = xp.zeros(5, dtype=xp.float64)

        i = argrelmin(z1)
        assert len(i) == 1
        xp_assert_equal(i[0], empty_array, check_dtype=False)

        z2 = xp.zeros((3, 5), dtype=xp.float64)

        row, col = argrelmin(z2, axis=0)
        xp_assert_equal(row, empty_array, check_dtype=False)
        xp_assert_equal(col, empty_array, check_dtype=False)

        row, col = argrelmin(z2, axis=1)
        xp_assert_equal(row, empty_array, check_dtype=False)
        xp_assert_equal(col, empty_array, check_dtype=False)

    @make_xp_test_case(argrelmax, argrelmin)
    @pytest.mark.skip_xp_backends(
        "dask.array", reason="Integer indexing of arrays with unknown chunks"
    )
    def test_basic(self, xp):
        # Note: the docstrings for the argrel{min,max,extrema} functions
        # do not give a guarantee of the order of the indices, so we'll
        # sort them before testing.

        x = xp.asarray([[1, 2, 2, 3, 2],
                        [2, 1, 2, 2, 3],
                        [3, 2, 1, 2, 2],
                        [2, 3, 2, 1, 2],
                        [1, 2, 3, 2, 1]])

        row, col = argrelmax(x, axis=0)
        order = xp.argsort(row)
        xp_assert_equal(row[order], xp.asarray([1, 2, 3]),
                        check_dtype=False)
        xp_assert_equal(col[order], xp.asarray([4, 0, 1]),
                        check_dtype=False)

        row, col = argrelmax(x, axis=1)
        order = xp.argsort(row)
        xp_assert_equal(row[order], xp.asarray([0, 3, 4]),
                        check_dtype=False)
        xp_assert_equal(col[order], xp.asarray([3, 1, 2]),
                        check_dtype=False)

        row, col = argrelmin(x, axis=0)
        order = xp.argsort(row)
        xp_assert_equal(row[order], xp.asarray([1, 2, 3]),
                        check_dtype=False)
        xp_assert_equal(col[order], xp.asarray([1, 2, 3]),
                        check_dtype=False)

        row, col = argrelmin(x, axis=1)
        order = xp.argsort(row)
        xp_assert_equal(row[order], xp.asarray([1, 2, 3]),
                        check_dtype=False)
        xp_assert_equal(col[order], xp.asarray([1, 2, 3]),
                        check_dtype=False)

    @make_xp_test_case(argrelmax)
    def test_highorder(self, xp):
        order = 2
        sigmas = [1.0, 2.0, 10.0, 5.0, 15.0]
        test_data, act_locs = _gen_gaussians_even(sigmas, 500)
        test_data[act_locs + order] = test_data[act_locs]*0.99999
        test_data[act_locs - order] = test_data[act_locs]*0.99999
        rel_max_locs = argrelmax(xp.asarray(test_data), order=order, mode='clip')[0]

        xp_assert_equal(rel_max_locs, xp.asarray(act_locs), check_dtype=False)

    @make_xp_test_case(argrelmax)
    @pytest.mark.skip_xp_backends(
        "dask.array", reason="unknown chunk sizes in test."
    )
    def test_2d_gaussians(self, xp):
        sigmas = [1.0, 2.0, 10.0]
        test_data, act_locs = _gen_gaussians_even(sigmas, 100)
        rot_factor = 20
        rot_range = np.arange(0, len(test_data)) - rot_factor
        test_data_2 = np.vstack([test_data, test_data[rot_range]])
        rel_max_rows, rel_max_cols = argrelmax(xp.asarray(test_data_2), axis=1, order=1)

        for rw in range(0, test_data_2.shape[0]):
            inds = (rel_max_rows == rw)
            xp_assert_equal(rel_max_cols[inds] - rot_factor*rw, xp.asarray(act_locs),
                            check_dtype=False)


@make_xp_test_case(argrelextrema)
def test_argrelextrema(xp):
    x = xp.asarray([0, 2, 0, 1, 0])
    (indices,) = argrelextrema(x, xp.greater)
    xp_assert_equal(indices, xp.asarray([1, 3]), check_dtype=False)


@make_xp_test_case(peak_prominences)
class TestPeakProminences:

    def test_empty(self, xp):
        """
        Test if an empty array is returned if no peaks are provided.
        """
        empty = xp.asarray([], dtype=xp.float64)
        empty_idx = xp.asarray(np.empty(0, dtype=np.intp))
        for x in (xp.asarray([1, 2, 3], dtype=xp.float64), empty):
            out = peak_prominences(x, empty)
            for arr, expected in zip(out, (empty, empty_idx, empty_idx), strict=True):
                xp_assert_equal(arr, expected)

    def test_basic(self, xp):
        """
        Test if height of prominences is correctly calculated in signal with
        rising baseline (peak widths are 1 sample).
        """
        # Prepare basic signal
        x = np.array([-1, 1.2, 1.2, 1, 3.2, 1.3, 2.88, 2.1])
        peaks = np.array([1, 2, 4, 6])
        lbases = np.array([0, 0, 0, 5])
        rbases = np.array([3, 3, 5, 7])
        proms = x[peaks] - np.maximum(x[lbases], x[rbases])
        # Test if calculation matches handcrafted result
        out = peak_prominences(xp.asarray(x), xp.asarray(peaks))
        xp_assert_equal(out[0], xp.asarray(proms), check_dtype=False)
        xp_assert_equal(out[1], xp.asarray(lbases), check_dtype=False)
        xp_assert_equal(out[2], xp.asarray(rbases), check_dtype=False)

    def test_edge_cases(self, xp):
        """
        Test edge cases.
        """
        # Peaks have same height, prominence and bases
        x = xp.asarray([0, 2, 1, 2, 1, 2, 0], dtype=xp.float64)
        peaks = xp.asarray([1, 3, 5])
        proms, lbases, rbases = peak_prominences(x, peaks)
        xp_assert_equal(proms, xp.asarray([2.0, 2, 2], dtype=xp.float64),
                        check_dtype=False)
        xp_assert_equal(lbases, xp.asarray([0, 0, 0]), check_dtype=False)
        xp_assert_equal(rbases, xp.asarray([6, 6, 6]), check_dtype=False)

        # Peaks have same height & prominence but different bases
        x = xp.asarray([0, 1, 0, 1, 0, 1, 0], dtype=xp.float64)
        peaks = xp.asarray([1, 3, 5])
        proms, lbases, rbases = peak_prominences(x, peaks)
        xp_assert_equal(proms, xp.asarray([1.0, 1, 1], dtype=xp.float64))
        xp_assert_equal(lbases, peaks - 1, check_dtype=False)
        xp_assert_equal(rbases, peaks + 1, check_dtype=False)

    def test_non_contiguous(self, xp):
        """
        Test with non-C-contiguous input arrays.
        """
        x = xp.asarray(np.repeat([-9, 9, 9, 0, 3, 1], 2), dtype=xp.float64)
        peaks = xp.asarray(np.repeat([1, 2, 4], 2))
        proms, lbases, rbases = peak_prominences(x[::2], peaks[::2])
        xp_assert_equal(proms, xp.asarray([9.0, 9, 2], dtype=xp.float64))
        xp_assert_equal(lbases, xp.asarray([0, 0, 3]), check_dtype=False)
        xp_assert_equal(rbases, xp.asarray([3, 3, 5]), check_dtype=False)

    def test_wlen(self, xp):
        """
        Test if wlen actually shrinks the evaluation range correctly.
        """
        x = xp.asarray([0, 1, 2, 3, 1, 0, -1])
        peak = xp.asarray([3])
        # Test rounding behavior of wlen
        proms = peak_prominences(x, peak)
        for prom, val in zip(proms, [3.0, 0, 6]):
            xp_assert_equal(prom, xp.asarray([val], dtype=prom.dtype))

        # gh-27282: a numpy float wlen was truncated instead of rounded up
        for wlen, i in [(8, 0), (7, 0), (6, 0), (5, 1), (3.2, 1), (3, 2),
                        (1.1, 2), (np.float32(3.2), 1), (np.float32(1.1), 2),
                        (np.float16(3.2), 1)]:
            proms = peak_prominences(x, peak, wlen)
            for prom, val in zip(proms, [3. - i, 0 + i, 6 - i]):
                xp_assert_equal(prom, xp.asarray([val], dtype=prom.dtype))

    def test_exceptions(self, xp):
        """
        Verify that exceptions and warnings are raised.
        """
        # x with dimension > 1
        with raises(ValueError, match='1-D array'):
            peak_prominences(xp.asarray([[0, 1, 1, 0]]), xp.asarray([1, 2]))
        # peaks with dimension > 1
        with raises(ValueError, match='1-D array'):
            peak_prominences(xp.asarray([0, 1, 1, 0]), xp.asarray([[1, 2]]))
        # x with dimension < 1
        with raises(ValueError, match='1-D array'):
            peak_prominences(xp.asarray(3), xp.asarray([0]))

        # empty x with supplied
        with raises(ValueError, match='not a valid index'):
            peak_prominences(xp.asarray([], dtype=xp.float64), xp.asarray([0]))
        # invalid indices with non-empty x
        for p in [-100, -1, 3, 1000]:
            with raises(ValueError, match='not a valid index'):
                peak_prominences(xp.asarray([1, 0, 2]), xp.asarray([p]))
        # wlen < 3
        with raises(ValueError, match='wlen'):
            peak_prominences(xp.arange(10), xp.asarray([3, 5]), wlen=1)

    @pytest.mark.xfail_xp_backends("cupy", reason="cupy does not raise.")
    def test_exceptions_safe_cast(self, xp):
        # this has been moved out of test_exceptions to allow for an individual
        # cupy xfail.
        # peaks is not cast-able to np.intp
        with raises(TypeError, match='cannot safely cast'):
            peak_prominences(xp.asarray([0, 1, 1, 0]),
                             xp.asarray([1.1, 2.3], dtype=xp.float64))

    @pytest.mark.xfail_xp_backends(
        "cupy", reason="CuPy does not emit PeakPropertyWarning"
    )
    def test_warnings(self, xp):
        """
        Verify that appropriate warnings are raised.
        """
        msg = "some peaks have a prominence of 0"
        for p in [0, 1, 2]:
            with warns(PeakPropertyWarning, match=msg):
                peak_prominences(xp.asarray([1, 0, 2]), xp.asarray([p]))
        with warns(PeakPropertyWarning, match=msg):
            peak_prominences(xp.asarray([0, 1, 1, 1, 0]), xp.asarray([2]), wlen=2)


@make_xp_test_case(peak_widths)
class TestPeakWidths:

    def test_empty(self, xp):
        """
        Test if an empty array is returned if no peaks are provided.
        """
        empty = xp.asarray([], dtype=xp.float64)
        for x in (empty, xp.asarray([1, 2, 3])):
            for arr in peak_widths(x, empty):
                xp_assert_equal(arr, empty)

    @pytest.mark.filterwarnings("ignore:some peaks have a width of 0")
    def test_basic(self, xp):
        """
        Test a simple use case with easy to verify results at different relative
        heights.
        """
        x = xp.asarray([1, 0, 1, 2, 1, 0, -1])
        peaks = xp.asarray([3])
        prominence = 2
        for rel_height, width_true, lip_true, rip_true in [
            (0., 0., 3., 3.),  # raises warning
            (0.25, 1., 2.5, 3.5),
            (0.5, 2., 2., 4.),
            (0.75, 3., 1.5, 4.5),
            (1., 4., 1., 5.),
            (2., 5., 1., 6.),
            (3., 5., 1., 6.)
        ]:
            width_calc, height, lip_calc, rip_calc = peak_widths(
                x, peaks, rel_height)
            xp_assert_close(width_calc, xp.asarray([width_true], dtype=xp.float64))
            xp_assert_close(height,
                            xp.asarray([2 - rel_height * prominence], dtype=xp.float64))
            xp_assert_close(lip_calc, xp.asarray([lip_true], dtype=xp.float64))
            xp_assert_close(rip_calc, xp.asarray([rip_true], dtype=xp.float64))

    def test_non_contiguous(self, xp):
        """
        Test with non-C-contiguous input arrays.
        """
        x = xp.asarray(np.repeat([0, 100, 50], 4))
        peaks = xp.asarray(np.repeat([1], 3))
        result = peak_widths(x[::4], peaks[::3])
        expected = xp.asarray([[0.75], [75], [0.75], [1.5]], dtype=xp.float64)
        for i, actual in enumerate(result):
            xp_assert_equal(actual, expected[i, ...])

    def test_exceptions(self, xp):
        """
        Verify that argument validation works as intended.
        """
        with raises(ValueError, match='1-D array'):
            # x with dimension > 1
            peak_widths(xp.zeros((3, 4)), xp.ones(3))
        with raises(ValueError, match='1-D array'):
            # x with dimension < 1
            peak_widths(xp.asarray(3), xp.asarray([0]))
        with raises(ValueError, match='1-D array'):
            # peaks with dimension > 1
            peak_widths(xp.arange(10),
                        xp.asarray(np.ones((3, 2), dtype=np.intp)))
        with raises(ValueError, match='1-D array'):
            # peaks with dimension < 1
            peak_widths(xp.arange(10), xp.asarray(3))
        with raises(ValueError, match='not a valid index'):
            # peak pos exceeds x.size
            peak_widths(xp.arange(10), xp.asarray([8, 11]))
        with raises(ValueError, match='not a valid index'):
            # empty x with peaks supplied
            peak_widths(xp.asarray([], dtype=xp.float64), xp.asarray([1, 2]))
        with raises(ValueError, match='rel_height'):
            # rel_height is < 0
            peak_widths(xp.asarray([0, 1, 0, 1, 0]), xp.asarray([1, 3]), rel_height=-1)
        with raises(TypeError, match='None'):
            # prominence data contains None
            peak_widths(xp.asarray([1, 2, 1]), xp.asarray([1]),
                        prominence_data=(None, None, None))

    @pytest.mark.xfail_xp_backends("cupy", reason="cupy does not raise.")
    def test_exceptions_safe_cast(self, xp):
        # this has been separated out from test_exceptions to allow for
        # an individual cupy xfail.
        with raises(TypeError, match='cannot safely cast'):
            # peak cannot be safely cast to intp
            peak_widths(xp.arange(10),
                        xp.asarray([1.1, 2.3], dtype=xp.float64))

    @pytest.mark.xfail_xp_backends(
        "cupy", reason="CuPy does not emit PeakPropertyWarning"
    )
    def test_warnings(self, xp):
        """
        Verify that appropriate warnings are raised.
        """
        msg = "some peaks have a width of 0"
        with warns(PeakPropertyWarning, match=msg):
            # Case: rel_height is 0
            peak_widths(xp.asarray([0, 1, 0]), xp.asarray([1]), rel_height=0)
        with warns(PeakPropertyWarning, match=msg):
            # Case: prominence is 0 and bases are identical
            peak_widths(
                xp.asarray([0, 1, 1, 1, 0]), xp.asarray([2]),
                prominence_data=(xp.asarray(np.array([0.], np.float64)),
                                 xp.asarray(np.array([2], np.intp)),
                                 xp.asarray(np.array([2], np.intp)))
            )

    def test_mismatching_prominence_data(self, xp):
        """Test with mismatching peak and / or prominence data."""
        x = xp.asarray([0, 1, 0])
        peak = xp.asarray([1])
        for i, (prominences, left_bases, right_bases) in enumerate([
            ((1.,), (-1,), (2,)),  # left base not in x
            ((1.,), (0,), (3,)),  # right base not in x
            ((1.,), (2,), (0,)),  # swapped bases same as peak
            ((1., 1.), (0, 0), (2, 2)),  # array shapes don't match peaks
            ((1., 1.), (0,), (2,)),  # arrays with different shapes
            ((1.,), (0, 0), (2,)),  # arrays with different shapes
            ((1.,), (0,), (2, 2))  # arrays with different shapes
        ]):
            # Make sure input is matches output of signal.peak_prominences
            prominence_data = (xp.asarray(prominences, dtype=xp.float64),
                               xp.asarray(np.array(left_bases, dtype=np.intp)),
                               xp.asarray(np.array(right_bases, dtype=np.intp)))
            # Test for correct exception
            if i < 3:
                match = "prominence data is invalid"
            else:
                match = "arrays in `prominence_data` must have the same shape"
            with raises(ValueError, match=match):
                peak_widths(x, peak, prominence_data=prominence_data)

    @pytest.mark.xfail_xp_backends(
        "cupy", reason="CuPy lacks the fix for scipy/scipy#20720"
    )
    def test_no_zero_division_with_prominence_data(self, xp):
        # Test with special prominence data that cause zero division error
        # regression test for gh-20720
        # note this is probably isn't a realistic input but reproduces
        # the original issue
        x = xp.asarray([0, 1, 1], dtype=xp.float64)
        peak = xp.asarray([1])
        prominence_data = (xp.asarray([-1.0], dtype=xp.float64),
                           xp.asarray(np.array([0], dtype=np.intp)),
                           xp.asarray(np.array([2], dtype=np.intp)))
        result = peak_widths(x, peak, prominence_data=prominence_data)
        result_expected = np.asarray([[0.5], [1.5], [1.], [1.5]])
        for actual, desired in zip(result, result_expected, strict=True):
            xp_assert_equal(actual, xp.asarray(desired))

    @pytest.mark.filterwarnings("ignore:some peaks have a width of 0")
    def test_intersection_rules(self, xp):
        """Test if x == eval_height counts as an intersection."""
        # Flatt peak with two possible intersection points if evaluated at 1
        x = xp.asarray([0, 1, 2, 1, 3, 3, 3, 1, 2, 1, 0])
        peaks = xp.asarray([5])
        # relative height is 0 -> width is 0 as well, raises warning
        result = peak_widths(x, peaks, rel_height=0)
        for actual, desired in zip(result, [0., 3., 5., 5.], strict=True):
            xp_assert_close(actual, xp.asarray([desired], dtype=xp.float64))
        # width_height == x counts as intersection -> nearest 1 is chosen
        result = peak_widths(x, peaks, rel_height=2/3)
        for actual, desired in zip(result, [4., 1., 3., 7.], strict=True):
            xp_assert_close(actual, xp.asarray([desired], dtype=xp.float64))


@make_xp_test_case(peak_prominences, peak_widths)
@pytest.mark.parametrize("wlen", [None, 3])
def test_prominence_data(xp, wlen):
    x = xp.asarray([0, 1, 4, 2, 0, 1, 3, 1, 0], dtype=xp.float64)
    peaks = xp.asarray([2, 6])

    prominence_data = peak_prominences(x, peaks, wlen=wlen)
    result = peak_widths(x, peaks, prominence_data=prominence_data)
    expected = peak_widths(x, peaks, wlen=wlen)

    for actual, desired in zip(result, expected, strict=True):
        xp_assert_equal(actual, desired)


@pytest.mark.uses_xp_capabilities(False, reason="Testing a private helper")
def test_unpack_condition_args(xp):
    """Verify parsing of condition arguments for `find_peaks`."""
    assert _unpack_condition_args(None) is None
    assert (None, None) == _unpack_condition_args((None, None))
    assert (1, None) == _unpack_condition_args(1)
    assert (1, None) == _unpack_condition_args((1, None))
    assert (None, 2) == _unpack_condition_args((None, 2))
    assert (3., 4.5) == _unpack_condition_args((3., 4.5))

    amin = xp.arange(10, dtype=xp.int64)
    amax = amin + 10
    lower, upper = _unpack_condition_args((amin, amax))
    assert lower is amin and upper is amax
    lower, upper = _unpack_condition_args(amin)
    assert lower is amin and upper is None

    lower, upper = _unpack_condition_args(xp.asarray([0., 2.], dtype=xp.float64))
    if is_numpy(xp):
        lower_ref, upper_ref = np.float64(0.), np.float64(2.)
    else:
        lower_ref, upper_ref = (
            xp.asarray(0., dtype=xp.float64), xp.asarray(2., dtype=xp.float64)
        )

    xp_assert_equal(lower, lower_ref)
    xp_assert_equal(upper, upper_ref)

    interval = xp.stack((amin, amax))
    lower, upper = _unpack_condition_args(interval)
    xp_assert_equal(lower, amin)
    xp_assert_equal(upper, amax)


def test_reduce_condition_args():
    """Verify reduction of array-valued borders to the current peaks."""
    x = np.arange(10)
    amin_true = x
    amax_true = amin_true + 10
    peaks = amin_true[1::2]

    amin_calc, amax_calc = _reduce_condition_args((amin_true, amax_true), x, peaks)
    xp_assert_equal(amin_calc, amin_true[peaks])
    xp_assert_equal(amax_calc, amax_true[peaks])

    with raises(ValueError, match="array size of lower"):
        _reduce_condition_args((amin_true, None), np.arange(11), peaks)
    with raises(ValueError, match="array size of upper"):
        _reduce_condition_args((None, amin_true), np.arange(11), peaks)


@make_xp_test_case(find_peaks)
class TestFindPeaks:

    # Keys of optionally returned properties
    property_keys = {'peak_heights', 'left_thresholds', 'right_thresholds',
                     'prominences', 'left_bases', 'right_bases', 'widths',
                     'width_heights', 'left_ips', 'right_ips'}

    def test_constant(self, xp):
        """
        Test behavior for signal without local maxima.
        """
        open_interval = (None, None)
        peaks, props = find_peaks(xp.ones(10, dtype=xp.float64),
                                  height=open_interval, threshold=open_interval,
                                  prominence=open_interval, width=open_interval)
        xp_assert_equal(peaks, xp.asarray([], dtype=xp.int64), check_dtype=False)
        for key in self.property_keys:
            xp_assert_equal(props[key], xp.asarray([], dtype=xp.float64),
                            check_dtype=False)

    def test_plateau_size(self, xp):
        """
        Test plateau size condition for peaks.
        """
        # Prepare signal with peaks with peak_height == plateau_size
        plateau_sizes = np.array([1, 2, 3, 4, 8, 20, 111])
        x = np.zeros(plateau_sizes.size * 2 + 1)
        x[1::2] = plateau_sizes
        repeats = np.ones(x.size, dtype=int)
        repeats[1::2] = x[1::2]
        x = np.repeat(x, repeats)

        # Test full output
        peaks, props = find_peaks(xp.asarray(x), plateau_size=(None, None))
        xp_assert_equal(peaks, xp.asarray([1, 3, 7, 11, 18, 33, 100]),
                        check_dtype=False)
        xp_assert_equal(props["plateau_sizes"], xp.asarray(plateau_sizes),
                        check_dtype=False)
        expected_peaks = np.array([1, 3, 7, 11, 18, 33, 100])
        xp_assert_equal(props["left_edges"],
                        xp.asarray(expected_peaks - (plateau_sizes - 1) // 2),
                        check_dtype=False)
        xp_assert_equal(props["right_edges"],
                        xp.asarray(expected_peaks + plateau_sizes // 2),
                        check_dtype=False)

        # Test conditions
        xp_assert_equal(find_peaks(xp.asarray(x), plateau_size=4)[0],
                        xp.asarray([11, 18, 33, 100]),
                        check_dtype=False)
        xp_assert_equal(find_peaks(xp.asarray(x), plateau_size=(None, 3.5))[0],
                        xp.asarray([1, 3, 7]),
                        check_dtype=False)
        xp_assert_equal(find_peaks(xp.asarray(x), plateau_size=(5, 50))[0],
                        xp.asarray([18, 33]),
                        check_dtype=False)

    def test_height_condition(self, xp):
        """
        Test height condition for peaks.
        """
        x = xp.asarray([0., 1/3, 0., 2.5, 0, 4., 0], dtype=xp.float64)
        peaks, props = find_peaks(x, height=(None, None))
        xp_assert_equal(peaks, xp.asarray([1, 3, 5]), check_dtype=False)
        xp_assert_equal(props['peak_heights'],
                        xp.asarray([1/3, 2.5, 4.], dtype=xp.float64),
                        check_dtype=False)
        xp_assert_equal(find_peaks(x, height=0.5)[0], xp.asarray([3, 5]),
                        check_dtype=False)
        xp_assert_equal(find_peaks(x, height=(None, 3))[0], xp.asarray([1, 3]),
                        check_dtype=False)
        xp_assert_equal(find_peaks(x, height=(2, 3))[0], xp.asarray([3]),
                        check_dtype=False)

    @pytest.mark.parametrize("condition", ["height", "threshold", "prominence",
                                           "width", "plateau_size"])
    @pytest.mark.parametrize("interval", [False, True])
    def test_array_condition(self, xp, condition, interval):
        x = xp.asarray([0., 2., 0., 2., 0., 2., 0.], dtype=xp.float64)
        lower = xp.asarray([0., 0., 0., 3., 0., 0., 0.], dtype=xp.float64)
        upper = xp.asarray([4., 4., 4., 4., 4., 0., 4.], dtype=xp.float64)
        bounds = (lower, upper) if interval else lower
        peaks, _ = find_peaks(x, **{condition: bounds})
        expected = xp.asarray([1] if interval else [1, 5])
        xp_assert_equal(peaks, expected, check_dtype=False)

    @pytest.mark.parametrize("condition", ["height", "threshold", "prominence",
                                           "width", "plateau_size"])
    @pytest.mark.parametrize("bounds", [1., (None, 2.), (1., 2.), [1., 2.]])
    @pytest.mark.xfail_xp_backends(
        "cupy", reason="CuPy treats 0-D condition bounds as non-scalar arrays"
    )
    def test_0d_condition(self, xp, condition, bounds):
        x = xp.asarray([0., 2., 0.], dtype=xp.float64)
        if isinstance(bounds, tuple):
            bounds = tuple(xp.asarray(b, dtype=xp.float64) if b is not None
                           else None for b in bounds)
        else:
            bounds = xp.asarray(bounds, dtype=xp.float64)

        peaks, _ = find_peaks(x, **{condition: bounds})
        xp_assert_equal(peaks, xp.asarray([1]), check_dtype=False)

    def test_threshold_condition(self, xp):
        """
        Test threshold condition for peaks.
        """
        x = xp.asarray([0, 2, 1, 4, -1], dtype=xp.float64)
        peaks, props = find_peaks(x, threshold=(None, None))
        xp_assert_equal(peaks, xp.asarray([1, 3]), check_dtype=False)
        xp_assert_equal(props['left_thresholds'],
                        xp.asarray([2.0, 3.0], dtype=xp.float64))
        xp_assert_equal(props['right_thresholds'],
                        xp.asarray([1.0, 5.0], dtype=xp.float64))
        xp_assert_equal(find_peaks(x, threshold=2)[0], xp.asarray([3]),
                        check_dtype=False)
        xp_assert_equal(find_peaks(x, threshold=3.5)[0],
                        xp.asarray([], dtype=xp.int64),
                        check_dtype=False)
        xp_assert_equal(find_peaks(x, threshold=(None, 5))[0],
                        xp.asarray([1, 3]),
                        check_dtype=False)
        xp_assert_equal(find_peaks(x, threshold=(None, 4))[0],
                        xp.asarray([1]),
                        check_dtype=False)
        xp_assert_equal(find_peaks(x, threshold=(2, 4))[0],
                        xp.asarray([], dtype=xp.int64),
                        check_dtype=False)

    def test_distance_condition(self, xp):
        """
        Test distance condition for peaks.
        """
        # Peaks of different height with constant distance 3
        peaks_all = np.arange(1, 21, 3)
        x = np.zeros(21)
        x[peaks_all] += np.linspace(1, 2, peaks_all.size)

        # Test if peaks with "minimal" distance are still selected (distance = 3)
        xp_assert_equal(find_peaks(xp.asarray(x), distance=3)[0], xp.asarray(peaks_all),
                        check_dtype=False)

        # Select every second peak (distance > 3)
        peaks_subset = find_peaks(xp.asarray(x), distance=3.0001)[0]
        # Test if peaks_subset is subset of peaks_all
        assert array_namespace(peaks_subset) == array_namespace(xp.asarray(x))
        peaks_all = xp.asarray(peaks_all, dtype=peaks_subset.dtype)
        assert xp.all(xp.any(peaks_subset[:, None] == peaks_all[None, :], axis=1))

        # Test if every second peak was removed
        dfs = peaks_subset[1:] - peaks_subset[:-1]
        xp_assert_equal(dfs, 6*xp.ones_like(dfs))

        # Test priority of peak removal
        x = [-2, 1, -1, 0, -3]
        peaks_subset = find_peaks(xp.asarray(x),
                                  distance=10)[0]  # use distance > x size
        xp_assert_equal(peaks_subset, xp.asarray([1]), check_dtype=False)

    def test_prominence_condition(self, xp):
        """
        Test prominence condition for peaks.
        """
        x = np.linspace(0, 10, 100)
        peaks_true = np.arange(1, 99, 2)
        offset = np.linspace(1, 10, peaks_true.size)
        x[peaks_true] += offset
        prominences = x[peaks_true] - x[peaks_true + 1]
        interval = (3, 9)
        keep = np.nonzero(
            (interval[0] <= prominences) & (prominences <= interval[1]))

        peaks_calc, properties = find_peaks(xp.asarray(x), prominence=interval)
        xp_assert_equal(peaks_calc, xp.asarray(peaks_true[keep]), check_dtype=False)
        xp_assert_equal(properties['prominences'], xp.asarray(prominences[keep]),
                        check_dtype=False)
        xp_assert_equal(properties['left_bases'],
                        xp.zeros_like(properties['left_bases']))
        xp_assert_equal(properties['right_bases'], xp.asarray(peaks_true[keep] + 1),
                        check_dtype=False)

    def test_width_condition(self, xp):
        """
        Test width condition for peaks.
        """
        x = xp.asarray([1, 0, 1, 2, 1, 0, -1, 4, 0])
        peaks, props = find_peaks(x, width=(None, 2), rel_height=0.75)
        assert peaks.shape == (1,)
        xp_assert_equal(peaks, 7*xp.ones_like(peaks))
        xp_assert_close(props['widths'], xp.asarray([1.35], dtype=xp.float64))
        xp_assert_close(props['width_heights'], xp.asarray([1.], dtype=xp.float64))
        xp_assert_close(props['left_ips'], xp.asarray([6.4], dtype=xp.float64))
        xp_assert_close(props['right_ips'], xp.asarray([7.75], dtype=xp.float64))

    def test_properties(self, xp):
        """
        Test returned properties.
        """
        open_interval = (None, None)
        x = xp.asarray([0, 1, 0, 2, 1.5, 0, 3, 0, 5, 9], dtype=xp.float64)
        peaks, props = find_peaks(x,
                                  height=open_interval, threshold=open_interval,
                                  prominence=open_interval, width=open_interval)
        assert array_namespace(peaks) == array_namespace(x)
        assert len(props) == len(self.property_keys)
        for key in self.property_keys:
            assert array_namespace(props[key]) == array_namespace(x)
            assert peaks.shape == props[key].shape

    def test_raises(self, xp):
        """
        Test exceptions raised by function.
        """
        with raises(ValueError, match="1-D array"):
            find_peaks(xp.asarray(1))
        with raises(ValueError, match="1-D array"):
            find_peaks(xp.ones((2, 2)))
        with raises(ValueError, match="distance"):
            find_peaks(xp.arange(10), distance=-1)

    @pytest.mark.filterwarnings("ignore:some peaks have a prominence of 0",
                                "ignore:some peaks have a width of 0")
    def test_wlen_smaller_plateau(self, xp):
        """
        Test behavior of prominence and width calculation if the given window
        length is smaller than a peak's plateau size.

        Regression test for gh-9110.
        """
        peaks, props = find_peaks(xp.asarray([0, 1, 1, 1, 0]), prominence=(None, None),
                                  width=(None, None), wlen=2)
        xp_assert_equal(peaks, 2 * xp.ones_like(peaks))
        xp_assert_equal(props["prominences"], xp.zeros_like(props["prominences"]))
        xp_assert_equal(props["widths"], xp.zeros_like(props["widths"]))
        xp_assert_equal(props["width_heights"], xp.ones_like(props["width_heights"]))
        for key in ("left_bases", "right_bases", "left_ips", "right_ips"):
            xp_assert_equal(props[key], peaks, check_dtype=False)

    @pytest.mark.parametrize("kwargs", [
        {},
        {"distance": 3.0},
        {"prominence": (None, None)},
        {"width": (None, 2)},

    ])
    def test_readonly_array(self, kwargs):
        """
        Test readonly arrays are accepted.
        """
        x = np.linspace(0, 10, 15)
        x_readonly = x.copy()
        x_readonly.flags.writeable = False

        peaks, _ = find_peaks(x)
        peaks_readonly, _ = find_peaks(x_readonly, **kwargs)

        xp_assert_close(peaks, peaks_readonly)

    def test_wrap_boundary_peaks(self):
        x = np.array([2, 0, 3, 1, 1])
        peaks, _ = find_peaks(x, wrap=False)
        assert_array_equal(peaks, [2])
        peaks, _ = find_peaks(x, wrap=True)
        assert_array_equal(peaks, [0, 2])

    def test_wrap_false_matches_default(self):
        x = np.array([0, 2, 0, 3, 0, 1, 0])
        assert_array_equal(find_peaks(x)[0], find_peaks(x, wrap=False)[0])

    def test_distance_wrap_keeps_taller(self):
        x = np.array([2, 0, 3, 1, 1])
        peaks, _ = find_peaks(x, distance=3, wrap=True)
        assert_array_equal(peaks, [2])

    def test_wrap_threshold(self):
        # Peak at index 0 has neighbours x[-1]=1 and x[1]=1, so with wrap its
        # threshold on both sides is 4. Without wrap it is not a peak at all.
        x = np.array([5, 1, 3, 1, 2, 1])
        peaks, props = find_peaks(x, threshold=2, wrap=True)
        assert 0 in peaks
        assert_array_equal(peaks, [0, 2])
        peaks, _ = find_peaks(x, threshold=2, wrap=False)
        assert 0 not in peaks

    def test_wrap_prominence(self):
        x = np.array([4, 1, 3, 1, 2, 1])
        peaks, props = find_peaks(x, prominence=(None, None), wrap=True)
        assert 0 in peaks
        assert len(props["prominences"]) == len(peaks)
        # The tallest peak must have the largest prominence
        assert peaks[np.argmax(props["prominences"])] == 0
        # Filtering by prominence must keep a subset of the unfiltered peaks
        filtered, _ = find_peaks(x, prominence=1.5, wrap=True)
        assert set(filtered) <= set(peaks)

    def test_wrap_width(self):
        x = np.array([4, 1, 3, 1, 2, 1])
        peaks, props = find_peaks(x, width=(None, None), wrap=True)
        assert len(props["widths"]) == len(peaks)
        assert np.all(props["widths"] > 0)
        # Index-like properties must be valid positions in the original signal
        for key in ("left_ips", "right_ips", "left_bases", "right_bases"):
            assert np.all(props[key] >= 0)
            assert np.all(props[key] < x.size)

    def test_wrap_properties_aligned_with_peaks(self):
        x = np.array([4, 1, 3, 1, 2, 1])
        peaks, props = find_peaks(x, height=0, prominence=0, width=0, wrap=True)
        for value in props.values():
            assert len(value) == len(peaks)
        assert_array_equal(props["peak_heights"], x[peaks])
        

@make_xp_test_case(find_peaks_cwt)
class TestFindPeaksCwt:

    def test_find_peaks_exact(self, xp):
        """
        Generate a series of gaussians and attempt to find the peak locations.
        """
        sigmas = [5.0, 3.0, 10.0, 20.0, 10.0, 50.0]
        num_points = 500
        test_data, act_locs = _gen_gaussians_even(sigmas, num_points)
        widths = np.arange(0.1, max(sigmas))
        found_locs = find_peaks_cwt(xp.asarray(test_data), xp.asarray(widths),
                                    gap_thresh=2, min_snr=0, min_length=None)
        xp_assert_equal(found_locs, xp.asarray(act_locs),
                        check_dtype=False,
                        err_msg="Found maximum locations did not equal those expected"
        )

    def test_find_peaks_withnoise(self, xp):
        """
        Verify that peak locations are (approximately) found
        for a series of gaussians with added noise.
        """
        sigmas = [5.0, 3.0, 10.0, 20.0, 10.0, 50.0]
        num_points = 500
        test_data, act_locs = _gen_gaussians_even(sigmas, num_points)
        widths = np.arange(0.1, max(sigmas))
        noise_amp = 0.07
        rng = np.random.default_rng(18181911)
        test_data += (rng.random(num_points) - 0.5)*(2*noise_amp)
        found_locs = find_peaks_cwt(xp.asarray(test_data), xp.asarray(widths),
                                    min_length=15, gap_thresh=1,
                                    min_snr=noise_amp / 5)

        err_msg ='Different number of peaks found than expected'
        assert found_locs.shape == act_locs.shape, err_msg
        diffs = xp.abs(found_locs - xp.asarray(act_locs, dtype=found_locs.dtype))
        max_diffs = xp.asarray(sigmas, dtype=xp.float64) / 5
        assert bool(xp.all(xp.astype(diffs, xp.float64) < max_diffs)), (
            f"Maximum location differed by more than {max_diffs}"
        )

    def test_find_peaks_nopeak(self, xp):
        """
        Verify that no peak is found in
        data that's just noise.
        """
        noise_amp = 1.0
        num_points = 100
        rng = np.random.RandomState(181819141)
        test_data = (rng.rand(num_points) - 0.5)*(2*noise_amp)
        widths = np.arange(10, 50)
        found_locs = find_peaks_cwt(xp.asarray(test_data), xp.asarray(widths),
                                    min_snr=5, noise_perc=30)
        xp_assert_equal(found_locs, xp.asarray([], dtype=xp.int64), check_dtype=False)

    def test_find_peaks_with_non_default_wavelets(self, xp):
        x = gaussian(200, 2)
        widths = np.array([1, 2, 3, 4])
        a = find_peaks_cwt(xp.asarray(x), xp.asarray(widths), wavelet=gaussian)

        xp_assert_equal(a, xp.asarray([100]), check_dtype=False)

    def test_find_peaks_window_size(self, xp):
        """
        Verify that window_size is passed correctly to private function and
        affects the result.
        """
        sigmas = [2.0, 2.0]
        num_points = 1000
        test_data, act_locs = _gen_gaussians_even(sigmas, num_points)
        widths = np.arange(0.1, max(sigmas), 0.2)
        noise_amp = 0.05
        rng = np.random.RandomState(18181911)
        test_data += (rng.rand(num_points) - 0.5)*(2*noise_amp)

        # Possibly contrived negative region to throw off peak finding
        # when window_size is too large
        test_data[250:320] -= 1

        found_locs = find_peaks_cwt(xp.asarray(test_data), xp.asarray(widths),
                                    gap_thresh=2, min_snr=3,
                                    min_length=None, window_size=None)
        assert array_namespace(found_locs) == array_namespace(xp.asarray(test_data))
        assert found_locs.shape != act_locs.shape

        found_locs = find_peaks_cwt(xp.asarray(test_data), xp.asarray(widths),
                                    gap_thresh=2, min_snr=3,
                                    min_length=None, window_size=20)
        assert array_namespace(found_locs) == array_namespace(xp.asarray(test_data))
        assert found_locs.shape == act_locs.shape

    def test_find_peaks_with_one_width(self, xp):
        """
        Verify that the `width` argument
        in `find_peaks_cwt` can be a float
        """
        xs = np.arange(0, np.pi, 0.05)
        test_data = np.sin(xs)
        widths = 1
        found_locs = find_peaks_cwt(xp.asarray(test_data), widths)

        xp_assert_equal(found_locs, xp.asarray([32]), check_dtype=False)


def test_array_like_inputs():
    """Python sequences remain accepted by the NumPy implementation."""
    xp_assert_equal(find_peaks([0, 1, 0])[0], np.array([1]), check_dtype=False)
    xp_assert_equal(peak_prominences([0, 1, 0], [1])[0], np.array([1.]))
    xp_assert_equal(peak_widths([0, 1, 0], [1])[0], np.array([1.]))
    xp_assert_equal(argrelmax([0, 1, 0])[0], np.array([1]), check_dtype=False)
