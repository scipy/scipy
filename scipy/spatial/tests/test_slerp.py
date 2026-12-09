import math
import warnings

import numpy as np

import pytest
from scipy.spatial import geometric_slerp
from scipy._lib._array_api import (make_xp_test_case, xp_assert_close,
                                   xp_vector_norm, xp_size)

skip_xp_backends = pytest.mark.skip_xp_backends


def _generate_spherical_points(ndim=3, n_pts=2):
    # generate uniform points on sphere
    # see: https://stackoverflow.com/a/23785326
    # tentatively extended to arbitrary dims
    # for 0-sphere it will always produce antipodes
    np.random.seed(123)
    points = np.random.normal(size=(n_pts, ndim))
    points /= np.linalg.norm(points, axis=1)[:, np.newaxis]
    return points[0], points[1]


@make_xp_test_case(geometric_slerp)
class TestGeometricSlerp:
    # Test various properties of the geometric slerp code

    @pytest.mark.parametrize("n_dims", [2, 3, 5, 7, 9])
    @pytest.mark.parametrize("n_pts", [0, 3, 17])
    def test_shape_property(self, xp, n_dims, n_pts):
        # geometric_slerp output shape should match
        # input dimensionality & requested number
        # of interpolation points
        start, end = map(xp.asarray, _generate_spherical_points(n_dims, 2))

        actual = geometric_slerp(start=start,
                                 end=end,
                                 t=xp.linspace(0, 1, n_pts, dtype=xp.float64))

        assert actual.shape == (n_pts, n_dims)

    @pytest.mark.parametrize("n_dims", [2, 3, 5, 7, 9])
    @pytest.mark.parametrize("n_pts", [3, 17])
    def test_include_ends(self, xp, n_dims, n_pts):
        # geometric_slerp should return a data structure
        # that includes the start and end coordinates
        # when t includes 0 and 1 ends
        # this is convenient for plotting surfaces represented
        # by interpolations for example

        # the generator doesn't work so well for the unit
        # sphere (it always produces antipodes), so use
        # custom values there
        start, end = map(xp.asarray, _generate_spherical_points(n_dims, 2))

        actual = geometric_slerp(start=start,
                                 end=end,
                                 t=xp.linspace(0, 1, n_pts, dtype=xp.float64))

        xp_assert_close(actual[0, :], start)
        xp_assert_close(actual[-1, :], end)

    @pytest.mark.parametrize("start, end", [
        # both arrays are not flat
        (np.zeros((1, 3)), np.ones((1, 3))),
        # only start array is not flat
        (np.zeros((1, 3)), np.ones(3)),
        # only end array is not flat
        (np.zeros(1), np.ones((3, 1))),
        ])
    def test_input_shape_flat(self, xp, start, end):
        # geometric_slerp should handle input arrays that are
        # not flat appropriately
        with pytest.raises(ValueError, match='one-dimensional'):
            geometric_slerp(start=xp.asarray(start),
                            end=xp.asarray(end),
                            t=xp.linspace(0, 1, 10))

    @pytest.mark.parametrize("start, end", [
        # 7-D and 3-D ends
        (np.zeros(7), np.ones(3)),
        # 2-D and 1-D ends
        (np.zeros(2), np.ones(1)),
        # empty, "3D" will also get caught this way
        (np.array([]), np.ones(3)),
        ])
    def test_input_dim_mismatch(self, xp, start, end):
        # geometric_slerp must appropriately handle cases where
        # an interpolation is attempted across two different
        # dimensionalities
        with pytest.raises(ValueError, match='dimensions'):
            geometric_slerp(start=xp.asarray(start),
                            end=xp.asarray(end),
                            t=xp.linspace(0, 1, 10))

    @pytest.mark.parametrize("start, end", [
        # both empty
        (np.array([]), np.array([])),
        ])
    def test_input_at_least1d(self, xp, start, end):
        # empty inputs to geometric_slerp must
        # be handled appropriately when not detected
        # by mismatch
        with pytest.raises(ValueError, match='at least two-dim'):
            geometric_slerp(start=xp.asarray(start),
                            end=xp.asarray(end),
                            t=xp.linspace(0, 1, 10))

    @pytest.mark.parametrize("start, end, expected", [
        # North and South Poles are definitely antipodes
        # but should be handled gracefully now
        (np.array([0, 0, 1.0]), np.array([0, 0, -1.0]), "warning"),
        # this case will issue a warning & be handled
        # gracefully as well;
        # North Pole was rotated very slightly
        # using r = R.from_euler('x', 0.035, degrees=True)
        # to achieve Euclidean distance offset from diameter by
        # 9.328908379124812e-08, within the default tol
        (np.array([0.00000000e+00,
                  -6.10865200e-04,
                  9.99999813e-01]), np.array([0, 0, -1.0]), "warning"),
        # this case should succeed without warning because a
        # sufficiently large
        # rotation was applied to North Pole point to shift it
        # to a Euclidean distance of 2.3036691931821451e-07
        # from South Pole, which is larger than tol
        (np.array([0.00000000e+00,
                  -9.59930941e-04,
                  9.99999539e-01]), np.array([0, 0, -1.0]), "success"),
        ])
    def test_handle_antipodes(self, xp, start, end, expected):
        # antipodal points must be handled appropriately;
        # there are an infinite number of possible geodesic
        # interpolations between them in higher dims
        start, end = xp.asarray(start), xp.asarray(end)
        t = xp.linspace(0, 1, 10)
        if expected == "warning":
            with pytest.warns(UserWarning, match='antipodes'):
                res = geometric_slerp(start=start, end=end, t=t)
        else:
            res = geometric_slerp(start=start, end=end, t=t)

        # antipodes or near-antipodes should still produce
        # slerp paths on the surface of the sphere (but they
        # may be ambiguous):
        xp_assert_close(xp_vector_norm(res, axis=1),
                        xp.ones(10, dtype=xp.float64))

    @pytest.mark.parametrize("start, end, expected", [
        # 2-D with n_pts=4 (two new interpolation points)
        # this is an actual circle
        (np.array([1, 0]),
         np.array([0, 1]),
         np.array([[1, 0],
                   [np.sqrt(3) / 2, 0.5],  # 30 deg on unit circle
                   [0.5, np.sqrt(3) / 2],  # 60 deg on unit circle
                   [0, 1]])),
        # likewise for 3-D (add z = 0 plane)
        # this is an ordinary sphere
        (np.array([1, 0, 0]),
         np.array([0, 1, 0]),
         np.array([[1, 0, 0],
                   [np.sqrt(3) / 2, 0.5, 0],
                   [0.5, np.sqrt(3) / 2, 0],
                   [0, 1, 0]])),
        # for 5-D, pad more columns with constants
        # zeros are easiest--non-zero values on unit
        # circle are more difficult to reason about
        # at higher dims
        (np.array([1, 0, 0, 0, 0]),
         np.array([0, 1, 0, 0, 0]),
         np.array([[1, 0, 0, 0, 0],
                   [np.sqrt(3) / 2, 0.5, 0, 0, 0],
                   [0.5, np.sqrt(3) / 2, 0, 0, 0],
                   [0, 1, 0, 0, 0]])),

    ])
    def test_straightforward_examples(self, xp, start, end, expected):
        # some straightforward interpolation tests, sufficiently
        # simple to use the unit circle to deduce expected values;
        # for larger dimensions, pad with constants so that the
        # data is N-D but simpler to reason about
        actual = geometric_slerp(start=xp.asarray(start, dtype=xp.float64),
                                 end=xp.asarray(end, dtype=xp.float64),
                                 t=xp.linspace(0, 1, 4, dtype=xp.float64))
        xp_assert_close(actual, xp.asarray(expected, dtype=xp.float64),
                        atol=1e-16)

    @pytest.mark.parametrize("start, end", [
        (np.array([1]),
         np.array([0])),
        (np.array([0]),
         np.array([1])),
        (np.array([-17.7]),
         np.array([165.9])),
     ])
    def test_0_sphere_handling(self, xp, start, end):
        # it does not make sense to interpolate the set of
        # two points that is the 0-sphere
        with pytest.raises(ValueError, match='at least two-dim'):
            _ = geometric_slerp(start=xp.asarray(start),
                                end=xp.asarray(end),
                                t=xp.linspace(0, 1, 4))

    @pytest.mark.parametrize("tol", [
        # an integer currently raises
        5,
        # string raises
        "7",
        # list and arrays also raise
        [5, 6, 7], np.array(9.0),
        ])
    def test_tol_type(self, xp, tol):
        # geometric_slerp() should raise if tol is not
        # a suitable float type
        with pytest.raises(ValueError, match='must be a float'):
            _ = geometric_slerp(start=xp.asarray([1, 0]),
                                end=xp.asarray([0, 1]),
                                t=xp.linspace(0, 1, 5),
                                tol=tol)

    @pytest.mark.parametrize("tol", [
        -5e-6,
        -7e-10,
        ])
    def test_tol_sign(self, xp, tol):
        # geometric_slerp() currently handles negative
        # tol values, as long as they are floats
        _ = geometric_slerp(start=xp.asarray([1, 0]),
                            end=xp.asarray([0, 1]),
                            t=xp.linspace(0, 1, 5),
                            tol=tol)

    @pytest.mark.parametrize("start, end", [
        # 1-sphere (circle) with one point at origin
        # and the other on the circle
        (np.array([1, 0]), np.array([0, 0])),
        # 2-sphere (normal sphere) with both points
        # just slightly off sphere by the same amount
        # in different directions
        (np.array([1 + 1e-6, 0, 0]),
         np.array([0, 1 - 1e-6, 0])),
        # same thing in 4-D
        (np.array([1 + 1e-6, 0, 0, 0]),
         np.array([0, 1 - 1e-6, 0, 0])),
        # NaN coordinates are not on the n-sphere
        (np.array([np.nan, 0]), np.array([0, 1])),
        ])
    def test_unit_sphere_enforcement(self, xp, start, end):
        # geometric_slerp() should raise on input that clearly
        # cannot be on an n-sphere of radius 1
        with pytest.raises(ValueError, match='unit n-sphere'):
            geometric_slerp(start=xp.asarray(start),
                            end=xp.asarray(end),
                            t=xp.linspace(0, 1, 5))

    @pytest.mark.parametrize("start, end", [
        # 1-sphere 45 degree case
        (np.array([1, 0]),
         np.array([np.sqrt(2) / 2.,
                   np.sqrt(2) / 2.])),
        # 2-sphere 135 degree case
        (np.array([1, 0]),
         np.array([-np.sqrt(2) / 2.,
                   np.sqrt(2) / 2.])),
        ])
    @pytest.mark.parametrize("t_func", [
        np.linspace, np.logspace])
    def test_order_handling(self, xp, start, end, t_func):
        # geometric_slerp() should handle scenarios with
        # ascending and descending t value arrays gracefully;
        # results should simply be reversed

        # for scrambled / unsorted parameters, the same values
        # should be returned, just in scrambled order

        num_t_vals = 20
        np.random.seed(789)
        forward_t_vals = t_func(0, 10, num_t_vals)
        # normalize to max of 1
        forward_t_vals /= forward_t_vals.max()
        shuffled_indices = np.arange(num_t_vals)
        np.random.shuffle(shuffled_indices)
        scramble_t_vals = forward_t_vals.copy()[shuffled_indices]

        start, end = xp.asarray(start), xp.asarray(end)
        forward_results = geometric_slerp(start=start,
                                          end=end,
                                          t=xp.asarray(forward_t_vals))
        reverse_results = geometric_slerp(start=start,
                                          end=end,
                                          t=xp.flip(xp.asarray(forward_t_vals)))
        scrambled_results = geometric_slerp(start=start,
                                            end=end,
                                            t=xp.asarray(scramble_t_vals))

        # check fidelity to input order
        xp_assert_close(forward_results, xp.flip(reverse_results, axis=0))
        xp_assert_close(xp.take(forward_results, xp.asarray(shuffled_indices),
                                axis=0),
                        scrambled_results)

    @pytest.mark.parametrize("t", [
        # string:
        "15, 5, 7",
        # complex numbers currently produce a warning
        # but not sure we need to worry about it too much:
        # [3 + 1j, 5 + 2j],
        ])
    def test_t_values_conversion(self, xp, t):
        with pytest.raises(TypeError, match="dtype"):
            _ = geometric_slerp(start=xp.asarray([1]),
                                end=xp.asarray([0]),
                                t=t)

    @skip_xp_backends(np_only=True, reason="array-likes are NumPy-specific")
    def test_accept_arraylike(self, xp):
        # array-like support requested by reviewer
        # in gh-10380
        actual = geometric_slerp([1, 0], [0, 1], [0, 1/3, 0.5, 2/3, 1])

        # expected values are based on visual inspection
        # of the unit circle for the progressions along
        # the circumference provided in t
        expected = np.array([[1, 0],
                             [np.sqrt(3) / 2, 0.5],
                             [np.sqrt(2) / 2,
                              np.sqrt(2) / 2],
                             [0.5, np.sqrt(3) / 2],
                             [0, 1]], dtype=np.float64)
        # Tyler's original Cython implementation of geometric_slerp
        # can pass at atol=0 here, but on balance we will accept
        # 1e-16 for an implementation that avoids Cython and
        # makes up accuracy ground elsewhere
        xp_assert_close(actual, expected, atol=1e-16)

    def test_scalar_t(self, xp):
        # when t is a scalar, return value is a single
        # interpolated point of the appropriate dimensionality
        # requested by reviewer in gh-10380
        actual = geometric_slerp(xp.asarray([1, 0]), xp.asarray([0, 1]), 0.5)
        expected = xp.asarray([math.sqrt(2) / 2,
                               math.sqrt(2) / 2], dtype=xp.float64)
        xp_assert_close(actual, expected)

    @pytest.mark.parametrize('start', [
        np.array([1, 0, 0]),
        np.array([0, 1]),
    ])
    @pytest.mark.parametrize('t', [
        np.array(1),
        np.array([1]),
        np.array([[1]]),
        np.array([[[1]]]),
        np.array([]),
        np.linspace(0, 1, 5),
    ])
    def test_degenerate_input(self, xp, start, t):
        expected = np.full((t.size,) + start.shape, start, dtype=np.float64)
        start, t = xp.asarray(start), xp.asarray(t)
        if t.ndim > 1:
            with pytest.raises(ValueError):
                geometric_slerp(start=start, end=start, t=t)
        else:
            actual = geometric_slerp(start=start, end=start, t=t)
            xp_assert_close(actual, xp.asarray(expected))

            # Check that degenerate and non-degenerate
            # inputs yield the same size
            non_degenerate = geometric_slerp(start=start,
                                             end=xp.flip(start), t=t)
            assert xp_size(actual) == xp_size(non_degenerate)

    @pytest.mark.parametrize('k', np.logspace(-10, -1, 10))
    def test_numerical_stability_pi(self, xp, k):
        # geometric_slerp should have excellent numerical
        # stability for angles approaching pi between
        # the start and end points
        angle = np.pi - k
        ts = xp.linspace(0, 1, 100, dtype=xp.float64)
        P = xp.asarray([1, 0, 0, 0], dtype=xp.float64)
        Q = xp.asarray([math.cos(angle), math.sin(angle), 0, 0], dtype=xp.float64)
        # the test should only be enforced for cases where
        # geometric_slerp determines that the input is actually
        # on the unit sphere
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            result = geometric_slerp(P, Q, ts, 1e-18)
            norms = xp_vector_norm(result, axis=1)
            error = xp.max(xp.abs(norms - 1))
            assert error < 4e-15

    @pytest.mark.parametrize('t', [
     [[0, 0.5]],
     [[[[[[[[[0, 0.5]]]]]]]]],
    ])
    def test_interpolation_param_ndim(self, xp, t):
        # regression test for gh-14465
        arr1 = xp.asarray([0, 1])
        arr2 = xp.asarray([1, 0])
        t = xp.asarray(t)

        with pytest.raises(ValueError):
            geometric_slerp(start=arr1,
                            end=arr2,
                            t=t)

        with pytest.raises(ValueError):
            geometric_slerp(start=arr1,
                            end=arr1,
                            t=t)


    @pytest.mark.parametrize("start, end, t, expected", [
        # verify intuitive cases for t > 1 or < 0 (extrapolation)

        # quarter way around the unit circle, doubling to
        # half way around (allowed antipode since non-ambiguous
        # geodesic):
        ([0, 1], [1, 0], 2, [0, -1]),
        # 1/8 way around the unit circle, quadrupling to half way
        # (another allowed non-ambiguous antipode)
        ([0, 1], [math.sqrt(2)/2, math.sqrt(2)/2], 4, [0, -1]),
        # 1/8 way around the unit circle, 6x to 3/4 way around (270 deg)
        ([0, 1], [math.sqrt(2)/2, math.sqrt(2)/2], 6, [-1, 0]),
        # 1/8 way around the unit circle, 7x to 315 deg
        ([0, 1], [math.sqrt(2)/2, math.sqrt(2)/2], 7,
         [-math.sqrt(2)/2, math.sqrt(2)/2]),
        # the above three extrapolations in reverse order should be returned
        # in that same order:
        ([0, 1],
         [math.sqrt(2)/2, math.sqrt(2)/2],
         [7, 6, 4],
         [[-math.sqrt(2)/2, math.sqrt(2)/2],
          [-1, 0],
          [0, -1]]),
        # same case in 3d (sphere), in the xy plane:
        ([0, 1, 0],
         [math.sqrt(2)/2, math.sqrt(2)/2, 0],
         [7, 6, 4],
         [[-math.sqrt(2)/2, math.sqrt(2)/2, 0],
          [-1, 0, 0],
          [0, -1, 0]]),
        # 1/8 way around the unit circle, moving 300 deg backwards
        # should end up at pi/6 (since there is no forward travel with
        # negative extrapolation)
        ([0, 1], [math.sqrt(2)/2, math.sqrt(2)/2], (-300/45), [math.sqrt(3)/2, 0.5]),
    ])
    def test_extrapolation_basic(self, xp, start, end, t, expected):
        actual_path = geometric_slerp(start=xp.asarray(start, dtype=xp.float64),
                                      end=xp.asarray(end, dtype=xp.float64),
                                      t=xp.asarray(t, dtype=xp.float64))
        xp_assert_close(actual_path, xp.asarray(expected, dtype=xp.float64),
                        atol=2e-16)

    @pytest.mark.parametrize("start, end, t, expected", [
    # cases where start and end proper are antipodes
    # and t > 1 or < 0; these cases should issue a warning due to
    # geodesic ambiguity

    # North to South on unit sphere, then back to North again;
    # there are an infinite number of possible routes, but they all
    # return back to North
    ([0, 0, 1], [0, 0, -1], -2, [0, 0, 1]),
    # move "backwards" to South pole via an infinite number
    # of possible routes
    ([0, 0, 1], [0, 0, -1], -1, [0, 0, -1]),
    ])
    def test_extrapolation_antipodes(self, xp, start, end, t, expected):
        with pytest.warns(UserWarning, match='antipodes'):
            actual_path = geometric_slerp(start=xp.asarray(start),
                                          end=xp.asarray(end),
                                          t=xp.asarray(t))
        xp_assert_close(actual_path, xp.asarray(expected, dtype=xp.float64),
                        atol=2.8e-16)
