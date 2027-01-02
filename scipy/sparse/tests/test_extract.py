"""test sparse matrix construction functions"""

import pytest

from numpy.testing import assert_equal
from scipy.sparse import coo_array, csr_matrix, csr_array, sparray

import numpy as np
from scipy.sparse import _extract


class TestExtract:
    def test_find_order_and_duplicates(self):
        row = np.array([0, 0, 1, 2, 2])
        col = np.array([0, 2, 1, 0, 3])
        data = np.array([1., 0., 3., 4., 5.])
        nz = data != 0
        for order in ([0, 1, 2, 3, 4], [4, 2, 0, 3, 1], [0, 1, 2, 4, 3]):
            A = coo_array((data[order], (row[order], col[order])))
            for B in (A, A.tocsr(), A.tocsc()):
                i, j, v = _extract.find(B)
                assert_equal(i, row[nz])
                assert_equal(j, col[nz])
                assert_equal(v, data[nz])

        # adjacent duplicates are still summed
        A = coo_array((data, (row, [0, 0, 1, 3, 3])))
        i, j, v = _extract.find(A)
        assert_equal(i, [0, 1, 2])
        assert_equal(j, [0, 1, 3])
        assert_equal(v, [1, 3, 9])

    def setup_method(self):
        self.cases = [
            csr_array([[1,2]]),
            csr_array([[1,0]]),
            csr_array([[0,0]]),
            csr_array([[1],[2]]),
            csr_array([[1],[0]]),
            csr_array([[0],[0]]),
            csr_array([[1,2],[3,4]]),
            csr_array([[0,1],[0,0]]),
            csr_array([[0,0],[1,0]]),
            csr_array([[0,0],[0,0]]),
            csr_array([[1,2,0,0,3],[4,5,0,6,7],[0,0,8,9,0]]),
            csr_array([[1,2,0,0,3],[4,5,0,6,7],[0,0,8,9,0]]).T,
        ]

    def test_find(self):
        for A in self.cases:
            I,J,V = _extract.find(A)
            B = csr_array((V,(I,J)), shape=A.shape)
            assert_equal(A.toarray(), B.toarray())

    def test_tril(self):
        for A in self.cases:
            B = A.toarray()
            for k in [-3,-2,-1,0,1,2,3]:
                assert_equal(_extract.tril(A,k=k).toarray(), np.tril(B,k=k))

    def test_triu(self):
        for A in self.cases:
            B = A.toarray()
            for k in [-3,-2,-1,0,1,2,3]:
                assert_equal(_extract.triu(A,k=k).toarray(), np.triu(B,k=k))

    @pytest.mark.filterwarnings("ignore:.*_matrix is being repl:DeprecationWarning")
    def test_array_vs_matrix(self):
        for A in self.cases:
            assert isinstance(_extract.tril(A), sparray)
            assert isinstance(_extract.triu(A), sparray)
            M = csr_matrix(A)
            assert not isinstance(_extract.tril(M), sparray)
            assert not isinstance(_extract.triu(M), sparray)


@pytest.mark.filterwarnings("ignore:.*_matrix is being repl:DeprecationWarning")
def test_deprecated_warnings_output_defaults_switch_from_spmatrix():
    A = np.array([[1, 2], [3, 0]])
    with pytest.deprecated_call(match=".*switching.*sparse array int"):
        _extract.tril(A)
    with pytest.deprecated_call(match=".*switching.*sparse array int"):
        _extract.triu(A)
