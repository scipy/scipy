import numpy as np
import itertools
from numpy.testing import assert_equal, assert_array_equal
import pytest
from pytest import raises as assert_raises
from scipy.spatial import SphericalVoronoi, distance
from scipy._lib._array_api import make_xp_test_case, xp_copy_to_numpy
from scipy._lib._array_api_no_0d import xp_assert_close, xp_assert_equal
from scipy.optimize import linear_sum_assignment
from scipy.constants import golden as phi
from scipy.special import gamma


TOL = 1E-10


def _generate_tetrahedron():
    return np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])


def _generate_cube():
    return np.array(list(itertools.product([-1, 1.], repeat=3)))


def _generate_octahedron():
    return np.array([[-1, 0, 0], [+1, 0, 0], [0, -1, 0],
                     [0, +1, 0], [0, 0, -1], [0, 0, +1]])


def _generate_dodecahedron():

    x1 = _generate_cube()
    x2 = np.array([[0, -phi, -1 / phi],
                   [0, -phi, +1 / phi],
                   [0, +phi, -1 / phi],
                   [0, +phi, +1 / phi]])
    x3 = np.array([[-1 / phi, 0, -phi],
                   [+1 / phi, 0, -phi],
                   [-1 / phi, 0, +phi],
                   [+1 / phi, 0, +phi]])
    x4 = np.array([[-phi, -1 / phi, 0],
                   [-phi, +1 / phi, 0],
                   [+phi, -1 / phi, 0],
                   [+phi, +1 / phi, 0]])
    return np.concatenate((x1, x2, x3, x4))


def _generate_icosahedron():
    x = np.array([[0, -1, -phi],
                  [0, -1, +phi],
                  [0, +1, -phi],
                  [0, +1, +phi]])
    return np.concatenate([np.roll(x, i, axis=1) for i in range(3)])


def _generate_polytope(name):
    polygons = ["triangle", "square", "pentagon", "hexagon", "heptagon",
                "octagon", "nonagon", "decagon", "undecagon", "dodecagon"]
    polyhedra = ["tetrahedron", "cube", "octahedron", "dodecahedron",
                 "icosahedron"]
    if name not in polygons and name not in polyhedra:
        raise ValueError("unrecognized polytope")

    if name in polygons:
        n = polygons.index(name) + 3
        thetas = np.linspace(0, 2 * np.pi, n, endpoint=False)
        p = np.vstack([np.cos(thetas), np.sin(thetas)]).T
    elif name == "tetrahedron":
        p = _generate_tetrahedron()
    elif name == "cube":
        p = _generate_cube()
    elif name == "octahedron":
        p = _generate_octahedron()
    elif name == "dodecahedron":
        p = _generate_dodecahedron()
    elif name == "icosahedron":
        p = _generate_icosahedron()

    return p / np.linalg.norm(p, axis=1, keepdims=True)


def _hypersphere_area(dim, radius):
    # https://en.wikipedia.org/wiki/N-sphere#Closed_forms
    return 2 * np.pi**(dim / 2) / gamma(dim / 2) * radius**(dim - 1)


def _sample_sphere(n, dim, seed=None):
    # Sample points uniformly at random from the hypersphere
    rng = np.random.RandomState(seed=seed)
    points = rng.randn(n, dim)
    points /= np.linalg.norm(points, axis=1, keepdims=True)
    return points


@make_xp_test_case(SphericalVoronoi)
class TestSphericalVoronoi:

    def setup_method(self):
        self.points = np.array([
            [-0.78928481, -0.16341094, 0.59188373],
            [-0.66839141, 0.73309634, 0.12578818],
            [0.32535778, -0.92476944, -0.19734181],
            [-0.90177102, -0.03785291, -0.43055335],
            [0.71781344, 0.68428936, 0.12842096],
            [-0.96064876, 0.23492353, -0.14820556],
            [0.73181537, -0.22025898, -0.6449281],
            [0.79979205, 0.54555747, 0.25039913]]
        )

    def test_constructor(self, xp):
        points = xp.asarray(self.points)
        center = xp.asarray([1., 2., 3.], dtype=xp.float64)
        origin = xp.zeros(3, dtype=xp.float64)
        radius = 2
        s1 = SphericalVoronoi(points)
        # user input checks in SphericalVoronoi now require
        # the radius / center to match the generators so adjust
        # accordingly here
        s2 = SphericalVoronoi(points * radius, radius)
        s3 = SphericalVoronoi(points + center, center=center)
        s4 = SphericalVoronoi(points * radius + center, radius, center)
        xp_assert_equal(s1.center, origin)
        assert_equal(s1.radius, 1)
        xp_assert_equal(s2.center, origin)
        assert_equal(s2.radius, 2)
        xp_assert_equal(s3.center, center)
        assert_equal(s3.radius, 1)
        xp_assert_equal(s4.center, center)
        assert_equal(s4.radius, radius)

    def test_constructor_memoryview(self):
        # Test a non-sequence/-ndarray based array-like
        s = SphericalVoronoi(memoryview(self.points))
        assert_array_equal(s.center, np.array([0, 0, 0]))
        assert_equal(s.radius, 1)

    def test_vertices_regions_translation_invariance(self, xp):
        points = xp.asarray(self.points)
        sv_origin = SphericalVoronoi(points)
        center = xp.asarray([1., 1., 1.], dtype=xp.float64)
        sv_translated = SphericalVoronoi(points + center, center=center)
        assert_equal(sv_origin.regions, sv_translated.regions)
        xp_assert_close(sv_origin.vertices + center, sv_translated.vertices)

    def test_vertices_regions_scaling_invariance(self, xp):
        points = xp.asarray(self.points)
        sv_unit = SphericalVoronoi(points)
        sv_scaled = SphericalVoronoi(points * 2, 2)
        assert_equal(sv_unit.regions, sv_scaled.regions)
        xp_assert_close(sv_unit.vertices * 2, sv_scaled.vertices)

    def test_old_radius_api_error(self, xp):
        with pytest.raises(ValueError, match='`radius` is `None`. *'):
            SphericalVoronoi(xp.asarray(self.points), radius=None)

    def test_sort_vertices_of_regions(self, xp):
        sv = SphericalVoronoi(xp.asarray(self.points))
        unsorted_regions = sv.regions
        sv.sort_vertices_of_regions()
        assert_equal(sorted(sv.regions), sorted(unsorted_regions))

    def test_sort_vertices_of_regions_flattened(self, xp):
        expected = sorted([[0, 6, 5, 2, 3], [2, 3, 10, 11, 8, 7], [0, 6, 4, 1],
                           [4, 8, 7, 5, 6], [9, 11, 10], [2, 7, 5],
                           [1, 4, 8, 11, 9], [0, 3, 10, 9, 1]])
        expected = list(itertools.chain(*sorted(expected)))
        sv = SphericalVoronoi(xp.asarray(self.points))
        sv.sort_vertices_of_regions()
        actual = list(itertools.chain(*sorted(sv.regions)))
        assert_array_equal(actual, expected)

    def test_sort_vertices_of_regions_dimensionality(self, xp):
        points = xp.asarray([[1, 0, 0, 0],
                             [0, 1, 0, 0],
                             [0, 0, 1, 0],
                             [0, 0, 0, 1],
                             [0.5, 0.5, 0.5, 0.5]])
        with pytest.raises(TypeError, match="three-dimensional"):
            sv = SphericalVoronoi(points)
            sv.sort_vertices_of_regions()

    def test_num_vertices(self, xp):
        # for any n >= 3, a spherical Voronoi diagram has 2n - 4
        # vertices; this is a direct consequence of Euler's formula
        # as explained by Dinis and Mamede (2010) Proceedings of the
        # 2010 International Symposium on Voronoi Diagrams in Science
        # and Engineering
        sv = SphericalVoronoi(xp.asarray(self.points))
        expected = self.points.shape[0] * 2 - 4
        actual = sv.vertices.shape[0]
        assert_equal(actual, expected)

    def test_voronoi_circles(self, xp):
        sv = SphericalVoronoi(xp.asarray(self.points))
        for i in range(sv.vertices.shape[0]):
            vertex = sv.vertices[i, :]
            distances = xp.linalg.vector_norm(sv.points - vertex, axis=1)
            closest = xp.sort(distances)[:3]
            xp_assert_close(closest, xp.broadcast_to(closest[:1], (3,)))

    def test_duplicate_point_handling(self, xp):
        # an exception should be raised for degenerate generators
        # related to Issue# 7046
        degenerate = xp.asarray(np.concatenate((self.points, self.points)))
        with assert_raises(ValueError):
            SphericalVoronoi(degenerate)

    def test_incorrect_radius_handling(self, xp):
        # an exception should be raised if the radius provided
        # cannot possibly match the input generators
        with assert_raises(ValueError):
            SphericalVoronoi(xp.asarray(self.points), radius=0.98)

    def test_incorrect_center_handling(self, xp):
        # an exception should be raised if the center provided
        # cannot possibly match the input generators
        with assert_raises(ValueError):
            SphericalVoronoi(xp.asarray(self.points),
                             center=xp.asarray([0.1, 0, 0]))

    @pytest.mark.parametrize("dim", range(2, 6))
    @pytest.mark.parametrize("shift", [False, True])
    def test_single_hemisphere_handling(self, dim, shift, xp):
        n = 10
        points = _sample_sphere(n, dim, seed=0)
        points[:, 0] = np.abs(points[:, 0])
        center = (np.arange(dim) + 1.) * shift
        points, center = xp.asarray(points + center), xp.asarray(center)
        sv = SphericalVoronoi(points, center=center)
        generators = xp.take(sv.points, xp.asarray(sv._simplices[:, 0]), axis=0)
        dots = xp.sum((sv.vertices - center) * (generators - center), axis=1)
        circumradii = xp.acos(xp.clip(dots, -1, 1))
        assert xp.max(circumradii) > np.pi / 2

    @pytest.mark.parametrize("n", [1, 2, 10])
    @pytest.mark.parametrize("dim", range(2, 6))
    @pytest.mark.parametrize("shift", [False, True])
    def test_rank_deficient(self, n, dim, shift, xp):
        center = (np.arange(dim) + 1) * shift
        points = _sample_sphere(n, dim - 1, seed=0)
        points = np.hstack([points, np.zeros((n, 1))])
        with pytest.raises(ValueError, match="Rank of input points"):
            SphericalVoronoi(xp.asarray(points + center),
                             center=xp.asarray(center))

    @pytest.mark.parametrize("dim", range(2, 6))
    def test_higher_dimensions(self, dim, xp):
        n = 100
        points = _sample_sphere(n, dim, seed=0)
        sv = SphericalVoronoi(xp.asarray(points))
        assert sv.vertices.shape[1] == dim
        assert len(sv.regions) == n

        # verify Euler characteristic
        cell_counts = []
        simplices = np.sort(sv._simplices)
        for i in range(1, dim + 1):
            cells = []
            for indices in itertools.combinations(range(dim), i):
                cells.append(simplices[:, list(indices)])
            cells = np.unique(np.concatenate(cells), axis=0)
            cell_counts.append(len(cells))
        expected_euler = 1 + (-1)**(dim-1)
        actual_euler = sum([(-1)**i * e for i, e in enumerate(cell_counts)])
        assert expected_euler == actual_euler

    @pytest.mark.parametrize("dim", range(2, 6))
    def test_cross_polytope_regions(self, dim, xp):
        # The hypercube is the dual of the cross-polytope, so the voronoi
        # vertices of the cross-polytope lie on the points of the hypercube.

        # generate points of the cross-polytope
        points = np.concatenate((-np.eye(dim), np.eye(dim)))
        sv = SphericalVoronoi(xp.asarray(points))
        assert all([len(e) == 2**(dim - 1) for e in sv.regions])

        # generate points of the hypercube
        expected = np.vstack(list(itertools.product([-1, 1], repeat=dim)))
        expected = expected.astype(np.float64) / np.sqrt(dim)

        # test that Voronoi vertices are correctly placed
        dist = distance.cdist(xp_copy_to_numpy(sv.vertices), expected)
        res = linear_sum_assignment(dist)
        assert dist[res].sum() < TOL

    @pytest.mark.parametrize("dim", range(2, 6))
    def test_hypercube_regions(self, dim, xp):
        # The cross-polytope is the dual of the hypercube, so the voronoi
        # vertices of the hypercube lie on the points of the cross-polytope.

        # generate points of the hypercube
        points = np.vstack(list(itertools.product([-1, 1], repeat=dim)))
        points = points.astype(np.float64) / np.sqrt(dim)
        sv = SphericalVoronoi(xp.asarray(points))

        # generate points of the cross-polytope
        expected = np.concatenate((-np.eye(dim), np.eye(dim)))

        # test that Voronoi vertices are correctly placed
        dist = distance.cdist(xp_copy_to_numpy(sv.vertices), expected)
        res = linear_sum_assignment(dist)
        assert dist[res].sum() < TOL

    @pytest.mark.parametrize("n", [10, 500])
    @pytest.mark.parametrize("dim", [2, 3])
    @pytest.mark.parametrize("radius", [0.5, 1, 2])
    @pytest.mark.parametrize("shift", [False, True])
    @pytest.mark.parametrize("single_hemisphere", [False, True])
    def test_area_reconstitution(self, n, dim, radius, shift,
                                 single_hemisphere, xp):
        points = _sample_sphere(n, dim, seed=0)

        # move all points to one side of the sphere for single-hemisphere test
        if single_hemisphere:
            points[:, 0] = np.abs(points[:, 0])

        center = (np.arange(dim) + 1) * shift
        points = radius * points + center

        sv = SphericalVoronoi(xp.asarray(points), radius=radius,
                              center=xp.asarray(center))
        areas = sv.calculate_areas()
        expected = xp.asarray(_hypersphere_area(dim, radius), dtype=xp.float64)
        xp_assert_close(xp.sum(areas), expected)

    @pytest.mark.parametrize("poly", ["triangle", "dodecagon",
                                      "tetrahedron", "cube", "octahedron",
                                      "dodecahedron", "icosahedron"])
    def test_equal_area_reconstitution(self, poly, xp):
        points = _generate_polytope(poly)
        n, dim = points.shape
        sv = SphericalVoronoi(xp.asarray(points))
        areas = sv.calculate_areas()
        expected = xp.full((n,), _hypersphere_area(dim, 1) / n, dtype=xp.float64)
        xp_assert_close(areas, expected)

    def test_area_unsupported_dimension(self, xp):
        dim = 4
        points = np.concatenate((-np.eye(dim), np.eye(dim)))
        sv = SphericalVoronoi(xp.asarray(points))
        with pytest.raises(TypeError, match="Only supported"):
            sv.calculate_areas()

    @pytest.mark.parametrize("dtype", ["float32", "float64"])
    @pytest.mark.parametrize("radius", [1, 1.])
    @pytest.mark.parametrize("center", [None, (1, 2, 3), (1., 2., 3.)])
    def test_attribute_types(self, radius, center, dtype, xp):
        points = radius * self.points
        if center is not None:
            points += center
            center = xp.asarray(center)

        points = xp.asarray(points, dtype=getattr(xp, dtype))
        sv = SphericalVoronoi(points, radius=radius, center=center)
        assert sv.points.dtype == xp.float64
        assert sv.center.dtype == xp.float64
        assert sv.vertices.dtype == xp.float64
        assert sv.calculate_areas().dtype == xp.float64
        assert isinstance(sv.radius, float)

    def test_region_types(self, xp):
        # Tests that region integer type does not change
        # See Issue #13412
        sv = SphericalVoronoi(xp.asarray(self.points))
        dtype = type(sv.regions[0][0])
        # also enforce nested list type per gh-19177
        for region in sv.regions:
            assert isinstance(region, list)
        sv.sort_vertices_of_regions()
        assert isinstance(sv.regions[0][0], dtype)
        sv.sort_vertices_of_regions()
        assert isinstance(sv.regions[0][0], dtype)
