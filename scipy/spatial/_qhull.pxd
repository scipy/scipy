# -*-cython-*-
"""
Qhull shared definitions, for use by other Cython modules

"""
#
# Copyright (C)  Pauli Virtanen, 2010.
#
# Distributed under the same BSD license as Scipy.
#

cdef extern from "numpy/ndarrayobject.h":
    cdef enum:
        NPY_MAXDIMS

cdef class DelaunayInfo:
    cdef int ndim
    cdef int npoints
    cdef int nsimplex
    cdef double *points
    cdef int *simplices
    cdef int *neighbors
    cdef double *equations
    cdef const double *transform  # `const` keeps this read-only. To be used downstream, not `transform_array`.
    cdef int *vertex_to_simplex
    cdef double paraboloid_scale
    cdef double paraboloid_shift
    cdef double *max_bound
    cdef double *min_bound
    cdef int *vertex_neighbors_indices
    cdef int *vertex_neighbors_indptr
    cdef object transform_array  # Hold a reference to the numpy transform object to keep alive

cdef DelaunayInfo _get_delaunay_info( obj,
                            int compute_transform,
                            int compute_vertex_to_simplex,
                            int compute_vertex_neighbors)

#
# N-D geometry
#

cdef int _barycentric_inside(int ndim, const double *transform,
                             const double *x, double *c, double eps) noexcept nogil

cdef void _barycentric_coordinate_single(int ndim, const double *transform,
                                         const double *x, double *c, int i) noexcept nogil

cdef void _barycentric_coordinates(int ndim, const double *transform,
                                   const double *x, double *c) noexcept nogil

#
# N+1-D geometry
#

cdef void _lift_point(DelaunayInfo d, const double *x, double *z) noexcept nogil

cdef double _distplane(DelaunayInfo d, int isimplex, double *point) noexcept nogil

#
# Finding simplices
#

cdef int _is_point_fully_outside(DelaunayInfo d, const double *x, double eps) noexcept nogil

cdef int _find_simplex_bruteforce(DelaunayInfo d, double *c, const double *x,
                                  double eps, double eps_broad) noexcept nogil

cdef int _find_simplex_directed(DelaunayInfo d, double *c, const double *x,
                                int *start, double eps, double eps_broad) noexcept nogil

cdef int _find_simplex(DelaunayInfo d, double *c, const double *x, int *start,
                       double eps, double eps_broad) noexcept nogil
