from abc import ABC

__all__ = ["SparseABC", "LinearOperatorABC", "issparse"]


class SparseABC(ABC):
    pass


class LinearOperatorABC(ABC):
    """Recognize linear operators without importing `scipy.sparse.linalg`.

    `LinearOperator` registers itself when its module is imported. Virtual
    registration preserves its public class hierarchy and metaclass.
    """


def issparse(x):
    """Is `x` either sparse array or sparse matrix type?

    Parameters
    ----------
    x : object
        object to check for being a sparse array or a sparse matrix

    Returns
    -------
    bool
        True if `x` is a sparse array or a sparse matrix, False otherwise

    Notes
    -----
    Use `sp.sparse.isspmatrix(x)` or `isinstance(x, sp.sparse.sparray)` to
    check between sparray or spmatrix.
    Use `a.format` to check the sparse format, e.g. `a.format == 'csr'`.

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.sparse import csr_array, csr_matrix, issparse
    >>> issparse(csr_matrix([[5]]))  # doctest: +SKIP
    True
    >>> issparse(csr_array([[5]]))
    True
    >>> issparse(np.array([[5]]))
    False
    >>> issparse(5)
    False
    """  # numpydoc ignore=SS03
    return isinstance(x, SparseABC)
