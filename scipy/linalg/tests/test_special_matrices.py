import pytest
import numpy as np
from numpy import array, eye
from numpy.testing import (assert_equal, assert_array_equal,
                           assert_array_almost_equal)
from pytest import raises as assert_raises

from scipy.fft import fft
from scipy.special import comb
from scipy.linalg import (toeplitz, hankel, circulant, hadamard, leslie, dft,
                          companion, block_diag,
                          helmert, hilbert, invhilbert, pascal, invpascal,
                          fiedler, fiedler_companion, eigvals,
                          convolution_matrix)
from numpy.linalg import cond
from scipy._external import array_api_extra as xpx
from scipy._lib._array_api import (make_xp_test_case, xp_assert_equal, xp_size,
                                   make_xp_pytest_param, xp_copy,
                                   xp_copy_to_numpy, xp_device,
                                   xp_assert_close, is_lazy_array, is_numpy)


@make_xp_test_case(toeplitz)
class TestToeplitz:

    def test_basic(self, xp):
        y = toeplitz(xp.asarray([1, 2, 3]))
        xp_assert_equal(y, xp.asarray([[1, 2, 3], [2, 1, 2], [3, 2, 1]]))
        y = toeplitz(xp.asarray([1, 2, 3]), xp.asarray([1, 4, 5]))
        xp_assert_equal(y, xp.asarray([[1, 4, 5], [2, 1, 4], [3, 2, 1]]))
        y = toeplitz(xp.asarray([1, 2]), xp.asarray([[1, 3, 4], [1, 5, 6]]))
        xp_assert_equal(y, xp.asarray([[[1, 3, 4], [2, 1, 3]],
                                       [[1, 5, 6], [2, 1, 5]]]))

    def test_list(self):
        y = toeplitz([1, 2, 3])
        assert_array_equal(y, [[1, 2, 3], [2, 1, 2], [3, 2, 1]])
        y = toeplitz([1, 2, 3], [1, 4, 5])
        assert_array_equal(y, [[1, 4, 5], [2, 1, 4], [3, 2, 1]])

    def test_empty(self, xp):
        y = toeplitz(xp.asarray([1., 2.]), xp.asarray([]))
        xp_assert_equal(y, xp.empty((2, 0)))

    def test_bool(self, xp):
        y = toeplitz(xp.asarray([True, False]))
        xp_assert_equal(y, xp.asarray([[True, False], [False, True]]))

    @pytest.mark.skip_xp_backends("dask.array", reason="dask/dask#11883")
    def test_complex_01(self, xp):
        data = (1.0 + xp.arange(3.0)) * (1.0 + 1.0j)
        x = xp_copy(data)
        t = toeplitz(x)
        # Calling toeplitz should not change x.
        xp_assert_equal(x, data)
        # According to the docstring, x should be the first column of t.
        col0 = t[:, 0]
        xp_assert_equal(col0, data)
        xp_assert_equal(t[0, 1:], xp.conj(data[1:]))

    def test_scalar_00(self):
        """Scalar arguments still produce a 2D array."""
        t = toeplitz(10)
        assert_array_equal(t, [[10]])
        t = toeplitz(10, 20)
        assert_array_equal(t, [[10]])

    def test_scalar_01(self, xp):
        c = xp.asarray([1, 2, 3])
        t = toeplitz(c, 1)
        xp_assert_equal(t, xp.asarray([[1], [2], [3]]))

    def test_scalar_02(self, xp):
        c = xp.asarray([1, 2, 3])
        t = toeplitz(c, xp.asarray(1))
        xp_assert_equal(t, xp.asarray([[1], [2], [3]]))

    def test_scalar_03(self, xp):
        c = xp.asarray([1, 2, 3])
        t = toeplitz(c, xp.asarray([1]))
        xp_assert_equal(t, xp.asarray([[1], [2], [3]]))

    def test_scalar_04(self, xp):
        r = xp.asarray([10, 2, 3])
        t = toeplitz(1, r)
        xp_assert_equal(t, xp.asarray([[1, 2, 3]]))


@make_xp_test_case(hankel)
class TestHankel:
    def test_basic(self, xp):
        y = hankel(xp.asarray([1, 2, 3]))
        xp_assert_equal(y, xp.asarray([[1, 2, 3], [2, 3, 0], [3, 0, 0]]))
        y = hankel(xp.asarray([1, 2]), xp.asarray([[2, 3, 4], [2, 5, 6]]))
        xp_assert_equal(y, xp.asarray([[[1, 2, 3], [2, 3, 4]],
                                       [[1, 2, 5], [2, 5, 6]]]))

    def test_empty(self, xp):
        xp_assert_equal(hankel(xp.asarray([])), xp.empty((0, 0)))
        y = hankel(xp.asarray([1., 2.]), xp.asarray([]))
        xp_assert_equal(y, xp.empty((2, 0)))

    def test_list(self):
        y = hankel([1, 2, 3], [3, 4, 5])
        assert_array_equal(y, [[1, 2, 3], [2, 3, 4], [3, 4, 5]])


@make_xp_test_case(circulant)
class TestCirculant:
    @pytest.mark.parametrize("dtype", [
        "float32", "float64",
        pytest.param("complex64", marks=pytest.mark.skip_xp_backends(
            "dask.array", reason="dask/dask#11883")),
        pytest.param("complex128", marks=pytest.mark.skip_xp_backends(
            "dask.array", reason="dask/dask#11883")),
    ])
    def test_basic(self, xp, dtype):
        dtype = getattr(xp, dtype)
        c = xp.asarray([1, 2, 3], dtype=dtype)
        if xp.isdtype(dtype, "complex floating"):
            c = c * (1 + 1j)
        expected = xp.asarray([[1, 3, 2], [2, 1, 3], [3, 2, 1]], dtype=dtype)
        if xp.isdtype(dtype, "complex floating"):
            expected = expected * (1 + 1j)
        xp_assert_equal(circulant(c), expected)

    def test_scalar(self, xp):
        xp_assert_equal(circulant(xp.asarray(10)), xp.asarray([[10]]))

    @pytest.mark.parametrize("shape", [(0,), (2, 0), (2, 3, 0), (2, 0, 3)])
    def test_empty(self, xp, shape):
        c = xp.empty(shape, dtype=xp.int32)
        expected = xp.empty(shape + (shape[-1],), dtype=c.dtype)
        xp_assert_equal(circulant(c), expected)

    def test_list(self):
        y = circulant([1, 2, 3])
        assert_array_equal(y, [[1, 3, 2], [2, 1, 3], [3, 2, 1]])


@make_xp_test_case(hadamard)
class TestHadamard:
    @pytest.mark.parametrize("n, expected", [
        (1, [[1]]),
        (2, [[1, 1], [1, -1]]),
        (4, [[1, 1, 1, 1],
             [1, -1, 1, -1],
             [1, 1, -1, -1],
             [1, -1, -1, 1]])
    ])
    def test_basic(self, n, expected, xp):
        y = hadamard(n, xp=xp)
        xp_assert_equal(y, expected)

    def test_input_validation(self):
        assert_raises(ValueError, hadamard, 0)
        assert_raises(ValueError, hadamard, 5)


@make_xp_test_case(leslie)
class TestLeslie:
    @pytest.mark.parametrize("f, s, msg", [([[1, 1], [2, 2]], [3, 4, 5], "f and s"),
                                           ([1, 2], [1, 2], "f and s"),
                                           ([1.], [], "s must be at least 1.")])
    def test_bad_shapes(self, f, s, msg, xp):
        with assert_raises(ValueError, match=msg):
            leslie(xp.asarray(f), xp.asarray(s))

    def test_basic(self, xp):
        a = leslie(xp.asarray([1., 2., 3.]), xp.asarray([0.25, 0.5]))
        expected = xp.asarray([[1.0, 2.0, 3.0],
                               [0.25, 0.0, 0.0],
                               [0.0, 0.5, 0.0]])
        xp_assert_equal(a, expected)


@make_xp_test_case(companion)
class TestCompanion:

    def test_bad_shapes(self, xp):
        for a in [xp.asarray(1.), xp.asarray([1.]), xp.asarray([])]:
            with pytest.raises(ValueError, match="at least 2"):
                companion(a)

    def test_zero_leading_coefficient(self, xp):
        a = xp.asarray([[1., 2., 3.], [0., 4., 5.]])
        if is_lazy_array(a):
            c = companion(a)
            assert not xp.any(xp.isnan(c[0, ...]))
            assert xp.all(xp.isnan(c[1, 0, :]))
        else:
            with pytest.raises(ValueError, match="must not be zero"):
                companion(a)

    @pytest.mark.parametrize('dtype', ["float32", "float64"])
    def test_basic(self, xp, dtype):
        dtype = getattr(xp, dtype)
        c = companion(xp.asarray([2.0, 5.0, -10.0], dtype=dtype))
        expected = xp.asarray([
            [-2.5, 5.0],
            [1.0, 0.0]], dtype=dtype)
        xp_assert_equal(c, expected)

        c = companion(xp.asarray([(1.0, 2.0, 3.0),
                                  (4.0, 5.0, 6.0)], dtype=dtype))
        expected = xp.asarray([
            ([-2.00, -3.00],
             [+1.00, +0.00]),
            ([-1.25, -1.50],
             [+1.00, +0.00])
        ], dtype=dtype)
        xp_assert_equal(c, expected)

        c = companion(xp.asarray([2.0, 4.0], dtype=dtype))
        xp_assert_equal(c, xp.asarray([[-2.0]], dtype=dtype))

    @pytest.mark.parametrize('dtype', ["complex64", "complex128"])
    def test_complex(self, xp, dtype):
        dtype = getattr(xp, dtype)
        c = companion(xp.asarray([1j, 2, 3j], dtype=dtype))
        expected = xp.asarray([[2j, -3], [1, 0]], dtype=dtype)
        xp_assert_equal(c, expected)

    def test_integer(self, xp):
        # Integer input is promoted to the default floating-point type before
        # negation; negating first would wrap around for unsigned input.
        c = companion(xp.asarray([2, 3, 4], dtype=xp.uint8))
        xp_assert_equal(c, xp.asarray([[-1.5, -2.0], [1.0, 0.0]]))

    def test_list(self):
        c = companion([1, 2, 3])
        assert_array_equal(c, array([[-2.0, -3.0], [1.0, 0.0]]))


@make_xp_test_case(block_diag)
class TestBlockDiag:
    def test_basic(self, xp):
        dtype = xp.asarray(1).dtype
        x = block_diag(xp.eye(2, dtype=dtype), xp.asarray([[1, 2], [3, 4], [5, 6]]),
                       xp.asarray([[1, 2, 3]]))
        xp_assert_equal(x, xp.asarray([[1, 0, 0, 0, 0, 0, 0],
                                       [0, 1, 0, 0, 0, 0, 0],
                                       [0, 0, 1, 2, 0, 0, 0],
                                       [0, 0, 3, 4, 0, 0, 0],
                                       [0, 0, 5, 6, 0, 0, 0],
                                       [0, 0, 0, 0, 1, 2, 3]]))

    def test_dtype(self, xp):
        x = block_diag(xp.asarray([[1.5]]))
        assert x.dtype == xpx.default_dtype(xp)

        x = block_diag(xp.asarray([[True]]))
        assert x.dtype == xp.bool

    def test_mixed_dtypes(self, xp):
        actual = block_diag(xp.asarray([[1.]]), xp.asarray([[1j]]))
        desired = xp.asarray([[1, 0], [0, 1j]])
        xp_assert_equal(actual, desired)

    def test_scalar_and_1d_args(self, xp):
        a = block_diag(xp.asarray(1))
        assert a.shape == (1, 1)
        xp_assert_equal(a, xp.asarray([[1]]))

        a = block_diag(xp.asarray([2, 3]), xp.asarray(4))
        xp_assert_equal(a, xp.asarray([[2, 3, 0], [0, 0, 4]]))

    def test_no_args(self):
        a = block_diag()
        assert a.ndim == 2
        assert a.nbytes == 0

    def test_empty_matrix_arg(self, xp):
        # regression test for gh-4596: check the shape of the result
        # for empty matrix inputs. Empty matrices are no longer ignored
        # (gh-4908) it is viewed as a shape (1, 0) matrix.
        dtype = xp.asarray(1).dtype
        a = block_diag(xp.asarray([[1, 0], [0, 1]]),
                       xp.asarray([], dtype=dtype),
                       xp.asarray([[2, 3], [4, 5], [6, 7]]))
        xp_assert_equal(a, xp.asarray([[1, 0, 0, 0],
                                       [0, 1, 0, 0],
                                       [0, 0, 0, 0],
                                       [0, 0, 2, 3],
                                       [0, 0, 4, 5],
                                       [0, 0, 6, 7]]))

    @pytest.mark.skip_xp_backends("dask.array", reason="dask/dask#11800")
    def test_zerosized_matrix_arg(self, xp):
        # test for gh-4908: check the shape of the result for
        # zero-sized matrix inputs, i.e. matrices with shape (0,n) or (n,0).
        # note that [[]] takes shape (1,0)
        dtype = xp.asarray(1).dtype
        a = block_diag(xp.asarray([[1, 0], [0, 1]]),
                       xp.asarray([[]], dtype=dtype),
                       xp.asarray([[2, 3], [4, 5], [6, 7]]),
                       xp.zeros([0, 2], dtype=dtype))
        xp_assert_equal(a, xp.asarray([[1, 0, 0, 0, 0, 0],
                                       [0, 1, 0, 0, 0, 0],
                                       [0, 0, 0, 0, 0, 0],
                                       [0, 0, 2, 3, 0, 0],
                                       [0, 0, 4, 5, 0, 0],
                                       [0, 0, 6, 7, 0, 0]]))


@make_xp_test_case(helmert)
class TestHelmert:
    def test_partial_order_one(self, xp):
        xp_assert_equal(helmert(1, xp=xp), xp.empty((0, 1)))

    def test_orthogonality(self, xp):
        atol = 1e-12 if xpx.default_dtype(xp) is xp.float64 else 5e-8
        for n in range(1, 7):
            H = helmert(n, full=True, xp=xp)
            Id = xp.eye(n)
            xp_assert_close(H @ H.T, Id, atol=atol)
            xp_assert_close(H.T @ H, Id, atol=atol)

    def test_subspace(self, xp):
        atol = 1e-12 if xpx.default_dtype(xp) is xp.float64 else 5e-8
        for n in range(2, 7):
            H_full = helmert(n, full=True, xp=xp)
            H_partial = helmert(n, xp=xp)
            for U in H_full[1:, :].T, H_partial.T:
                C = xp.eye(n) - xp.full((n, n), 1 / n)
                xp_assert_close(U @ U.T, C)
                xp_assert_close(U.T @ U, xp.eye(n-1), atol=atol)


@make_xp_test_case(hilbert)
class TestHilbert:
    def test_basic(self, xp):
        h3 = xp.asarray([[1.0, 1/2., 1/3.],
                         [1/2., 1/3., 1/4.],
                         [1/3., 1/4., 1/5.]])
        xp_assert_close(hilbert(3, xp=xp), h3, atol=1e-14)

        xp_assert_close(hilbert(1, xp=xp), xp.asarray([[1.0]]), atol=1e-14)

        xp_assert_equal(hilbert(0, xp=xp), xp.empty((0, 0)))


@make_xp_test_case(invhilbert)
class TestInvHilbert:

    def test_basic(self, xp):
        dtype = xpx.default_dtype(xp)
        invh1 = [[1]]
        xp_assert_equal(invhilbert(1, exact=True, xp=xp),
                        xp.asarray(invh1, dtype=xp.int64))
        xp_assert_equal(invhilbert(1, xp=xp), xp.asarray(invh1, dtype=dtype))

        invh2 = [[4, -6],
                 [-6, 12]]
        xp_assert_equal(invhilbert(2, exact=True, xp=xp),
                        xp.asarray(invh2, dtype=xp.int64))
        xp_assert_close(invhilbert(2, xp=xp), xp.asarray(invh2, dtype=dtype))

        invh3 = [[9, -36, 30],
                 [-36, 192, -180],
                 [30, -180, 180]]
        xp_assert_equal(invhilbert(3, exact=True, xp=xp),
                        xp.asarray(invh3, dtype=xp.int64))
        xp_assert_close(invhilbert(3, xp=xp), xp.asarray(invh3, dtype=dtype))

        invh4 = [[16, -120, 240, -140],
                 [-120, 1200, -2700, 1680],
                 [240, -2700, 6480, -4200],
                 [-140, 1680, -4200, 2800]]
        xp_assert_equal(invhilbert(4, exact=True, xp=xp),
                        xp.asarray(invh4, dtype=xp.int64))
        xp_assert_close(invhilbert(4, xp=xp), xp.asarray(invh4, dtype=dtype))

        invh5 = [[25, -300, 1050, -1400, 630],
                 [-300, 4800, -18900, 26880, -12600],
                 [1050, -18900, 79380, -117600, 56700],
                 [-1400, 26880, -117600, 179200, -88200],
                 [630, -12600, 56700, -88200, 44100]]
        xp_assert_equal(invhilbert(5, exact=True, xp=xp),
                        xp.asarray(invh5, dtype=xp.int64))
        xp_assert_close(invhilbert(5, xp=xp), xp.asarray(invh5, dtype=dtype))

        invh17 = array([
            [289, -41616, 1976760, -46124400, 629598060, -5540462928,
             33374693352, -143034400080, 446982500250, -1033026222800,
             1774926873720, -2258997839280, 2099709530100, -1384423866000,
             613101997800, -163493866080, 19835652870],
            [-41616, 7990272, -426980160, 10627061760, -151103534400,
             1367702848512, -8410422724704, 36616806420480, -115857864064800,
             270465047424000, -468580694662080, 600545887119360,
             -561522320049600, 372133135180800, -165537539406000,
             44316454993920, -5395297580640],
            [1976760, -426980160, 24337869120, -630981792000, 9228108708000,
             -85267724461920, 532660105897920, -2348052711713280,
             7504429831470000, -17664748409880000, 30818191841236800,
             -39732544853164800, 37341234283298400, -24857330514030000,
             11100752642520000, -2982128117299200, 364182586693200],
            [-46124400, 10627061760, -630981792000, 16826181120000,
             -251209625940000, 2358021022156800, -14914482965141760,
             66409571644416000, -214015221119700000, 507295338950400000,
             -890303319857952000, 1153715376477081600, -1089119333262870000,
             727848632044800000, -326170262829600000, 87894302404608000,
             -10763618673376800],
            [629598060, -151103534400, 9228108708000,
             -251209625940000, 3810012660090000, -36210360321495360,
             231343968720664800, -1038687206500944000, 3370739732635275000,
             -8037460526495400000, 14178080368737885600, -18454939322943942000,
             17489975175339030000, -11728977435138600000, 5272370630081100000,
             -1424711708039692800, 174908803442373000],
            [-5540462928, 1367702848512, -85267724461920, 2358021022156800,
             -36210360321495360, 347619459086355456, -2239409617216035264,
             10124803292907663360, -33052510749726468000,
             79217210949138662400, -140362995650505067440,
             183420385176741672960, -174433352415381259200,
             117339159519533952000, -52892422160973595200,
             14328529177999196160, -1763080738699119840],
            [33374693352, -8410422724704, 532660105897920,
             -14914482965141760, 231343968720664800, -2239409617216035264,
             14527452132196331328, -66072377044391477760,
             216799987176909536400, -521925895055522958000,
             928414062734059661760, -1217424500995626443520,
             1161358898976091015200, -783401860847777371200,
             354015418167362952000, -96120549902411274240,
             11851820521255194480],
            [-143034400080, 36616806420480, -2348052711713280,
             66409571644416000, -1038687206500944000, 10124803292907663360,
             -66072377044391477760, 302045152202932469760,
             -995510145200094810000, 2405996923185123840000,
             -4294704507885446054400, 5649058909023744614400,
             -5403874060541811254400, 3654352703663101440000,
             -1655137020003255360000, 450325202737117593600,
             -55630994283442749600],
            [446982500250, -115857864064800, 7504429831470000,
             -214015221119700000, 3370739732635275000, -33052510749726468000,
             216799987176909536400, -995510145200094810000,
             3293967392206196062500, -7988661659013106500000,
             14303908928401362270000, -18866974090684772052000,
             18093328327706957325000, -12263364009096700500000,
             5565847995255512250000, -1517208935002984080000,
             187754605706619279900],
            [-1033026222800, 270465047424000, -17664748409880000,
             507295338950400000, -8037460526495400000, 79217210949138662400,
             -521925895055522958000, 2405996923185123840000,
             -7988661659013106500000, 19434404971634224000000,
             -34894474126569249192000, 46141453390504792320000,
             -44349976506971935800000, 30121928988527376000000,
             -13697025107665828500000, 3740200989399948902400,
             -463591619028689580000],
            [1774926873720, -468580694662080,
             30818191841236800, -890303319857952000, 14178080368737885600,
             -140362995650505067440, 928414062734059661760,
             -4294704507885446054400, 14303908928401362270000,
             -34894474126569249192000, 62810053427824648545600,
             -83243376594051600326400, 80177044485212743068000,
             -54558343880470209780000, 24851882355348879230400,
             -6797096028813368678400, 843736746632215035600],
            [-2258997839280, 600545887119360, -39732544853164800,
             1153715376477081600, -18454939322943942000, 183420385176741672960,
             -1217424500995626443520, 5649058909023744614400,
             -18866974090684772052000, 46141453390504792320000,
             -83243376594051600326400, 110552468520163390156800,
             -106681852579497947388000, 72720410752415168870400,
             -33177973900974346080000, 9087761081682520473600,
             -1129631016152221783200],
            [2099709530100, -561522320049600, 37341234283298400,
             -1089119333262870000, 17489975175339030000,
             -174433352415381259200, 1161358898976091015200,
             -5403874060541811254400, 18093328327706957325000,
             -44349976506971935800000, 80177044485212743068000,
             -106681852579497947388000, 103125790826848015808400,
             -70409051543137015800000, 32171029219823375700000,
             -8824053728865840192000, 1098252376814660067000],
            [-1384423866000, 372133135180800,
             -24857330514030000, 727848632044800000, -11728977435138600000,
             117339159519533952000, -783401860847777371200,
             3654352703663101440000, -12263364009096700500000,
             30121928988527376000000, -54558343880470209780000,
             72720410752415168870400, -70409051543137015800000,
             48142941226076592000000, -22027500987368499000000,
             6049545098753157120000, -753830033789944188000],
            [613101997800, -165537539406000,
             11100752642520000, -326170262829600000, 5272370630081100000,
             -52892422160973595200, 354015418167362952000,
             -1655137020003255360000, 5565847995255512250000,
             -13697025107665828500000, 24851882355348879230400,
             -33177973900974346080000, 32171029219823375700000,
             -22027500987368499000000, 10091416708498869000000,
             -2774765838662800128000, 346146444087219270000],
            [-163493866080, 44316454993920, -2982128117299200,
             87894302404608000, -1424711708039692800,
             14328529177999196160, -96120549902411274240,
             450325202737117593600, -1517208935002984080000,
             3740200989399948902400, -6797096028813368678400,
             9087761081682520473600, -8824053728865840192000,
             6049545098753157120000, -2774765838662800128000,
             763806510427609497600, -95382575704033754400],
            [19835652870, -5395297580640, 364182586693200, -10763618673376800,
             174908803442373000, -1763080738699119840, 11851820521255194480,
             -55630994283442749600, 187754605706619279900,
             -463591619028689580000, 843736746632215035600,
             -1129631016152221783200, 1098252376814660067000,
             -753830033789944188000, 346146444087219270000,
             -95382575704033754400, 11922821963004219300]
        ])
        if is_numpy(xp):
            assert_array_equal(invhilbert(17, exact=True, xp=xp), invh17)
        else:
            with pytest.raises(ValueError, match="object dtype"):
                invhilbert(17, exact=True, xp=xp)
        rtol = 1e-12 if dtype == xp.float64 else 1e-6
        xp_assert_close(invhilbert(17, xp=xp),
                        xp.asarray(invh17.astype(float).tolist(), dtype=dtype),
                        rtol=rtol)

    def test_empty_and_device(self, xp):
        dtype = xpx.default_dtype(xp)
        device = xp_device(xp.asarray(0))
        xp_assert_equal(invhilbert(0, xp=xp, device=device),
                        xp.empty((0, 0), dtype=dtype, device=device))
        xp_assert_equal(invhilbert(0, exact=True, xp=xp, device=device),
                        xp.empty((0, 0), dtype=xp.int64, device=device))
        res = invhilbert(3, exact=True, xp=xp, device=device)
        assert xp_device(res) == device

        # Boundary n=14 fits in int64; n=15 requires object dtype (NumPy only)
        invh14 = invhilbert(14, exact=True, xp=xp)
        assert invh14.dtype == xp.int64
        assert invh14.shape == (14, 14)
        if is_numpy(xp):
            assert invhilbert(15, exact=True, xp=xp).dtype == object
        else:
            with pytest.raises(ValueError, match="object dtype"):
                invhilbert(15, exact=True, xp=xp)

    def test_inverse(self, xp):
        dtype = xpx.default_dtype(xp)
        n_max = 10 if dtype == xp.float64 else 6
        eps = float(xp.finfo(dtype).eps)
        for n in range(1, n_max):
            a = hilbert(n, xp=xp)
            b = invhilbert(n, xp=xp)
            # The Hilbert matrix is increasingly badly conditioned,
            # so take that into account in the test
            c = cond(hilbert(n))
            tol = 5 * eps * c
            xp_assert_close(a @ b, xp.eye(n, dtype=dtype), atol=tol, rtol=tol)


@make_xp_test_case(pascal)
class TestPascal:

    cases = [
        (1, [[1]], [[1]]),
        (2, [[1, 1],
             [1, 2]],
            [[1, 0],
             [1, 1]]),
        (3, [[1, 1, 1],
             [1, 2, 3],
             [1, 3, 6]],
            [[1, 0, 0],
             [1, 1, 0],
             [1, 2, 1]]),
        (4, [[1, 1, 1, 1],
             [1, 2, 3, 4],
             [1, 3, 6, 10],
             [1, 4, 10, 20]],
            [[1, 0, 0, 0],
             [1, 1, 0, 0],
             [1, 2, 1, 0],
             [1, 3, 3, 1]]),
    ]

    def _exact_dtype(self, xp, device=None):
        if is_numpy(xp):
            return np.uint64
        unsigned_dtypes = xp.__array_namespace_info__().dtypes(
            kind="unsigned integer", device=device
        )
        return unsigned_dtypes.get("uint64", xp.int64)

    def check_case(self, n, sym, low, xp):
        int_dt = self._exact_dtype(xp)
        flt_dt = xpx.default_dtype(xp)
        sym_int = xp.asarray(sym, dtype=int_dt)
        low_int = xp.asarray(low, dtype=int_dt)
        sym_flt = xp.asarray(sym, dtype=flt_dt)
        low_flt = xp.asarray(low, dtype=flt_dt)

        xp_assert_equal(pascal(n, xp=xp), sym_int)
        xp_assert_equal(pascal(n, kind='lower', xp=xp), low_int)
        xp_assert_equal(pascal(n, kind='upper', xp=xp), low_int.T)
        xp_assert_close(pascal(n, exact=False, xp=xp), sym_flt)
        xp_assert_close(pascal(n, exact=False, kind='lower', xp=xp), low_flt)
        xp_assert_close(pascal(n, exact=False, kind='upper', xp=xp), low_flt.T)

    def test_cases(self, xp):
        for n, sym, low in self.cases:
            self.check_case(n, sym, low, xp)

    def test_empty_and_device(self, xp):
        device = xp_device(xp.asarray(0))
        int_dt = self._exact_dtype(xp, device=device)
        flt_dt = xpx.default_dtype(xp)
        for kind in ('symmetric', 'lower', 'upper'):
            xp_assert_equal(pascal(0, kind=kind, xp=xp, device=device),
                            xp.empty((0, 0), dtype=int_dt, device=device))
            xp_assert_equal(
                pascal(0, kind=kind, exact=False, xp=xp, device=device),
                xp.empty((0, 0), dtype=flt_dt, device=device),
            )
        res = pascal(4, xp=xp, device=device)
        assert xp_device(res) == device

    def test_big(self, xp):
        if is_numpy(xp):
            p = pascal(50, xp=xp)
            assert p[-1, -1] == comb(98, 49, exact=True)
        else:
            with pytest.raises(ValueError, match="object dtype"):
                pascal(50, xp=xp)

    def test_threshold(self, xp):
        # Regression test.  An early version of `pascal` returned an
        # array of type np.uint64 for n=35, but that data type is too small
        # to hold p[-1, -1].  The second assert_equal below would fail
        # because p[-1, -1] overflowed.
        p = pascal(34, xp=xp)
        p_np = xp_copy_to_numpy(p)
        assert_equal(2 * int(p_np[-1, -2]), int(p_np[-1, -1]), err_msg="n = 34")
        if is_numpy(xp):
            p = pascal(35, xp=xp)
            assert_equal(2. * p.item(-1, -2), 1. * p.item(-1, -1), err_msg="n = 35")
        else:
            with pytest.raises(ValueError, match="object dtype"):
                pascal(35, xp=xp)


@make_xp_test_case(invpascal)
class TestInvPascal:

    def test_invpascal(self, xp):
        flt_dt = xpx.default_dtype(xp)

        def check_invpascal(n, kind, exact):
            ip = invpascal(n, kind=kind, exact=exact, xp=xp)
            p = pascal(n, kind=kind, exact=exact, xp=xp)
            # Matrix-multiply ip and p, and check that we get the identity matrix.
            # We can't use the simple expression e = ip.dot(p), because when
            # n < 35 and exact is True, p.dtype is uint64 and ip.dtype is
            # int64. The product of those dtypes is float64, which loses
            # precision when n is greater than 18. Instead we'll cast both to
            # object arrays, and then multiply.
            ip_np = ip if is_numpy(xp) else xp_copy_to_numpy(ip)
            p_np = p if is_numpy(xp) else xp_copy_to_numpy(p)
            e = ip_np.astype(object).dot(p_np.astype(object))
            assert_array_equal(e, eye(n),
                               err_msg=f"n={n}  kind={kind!r} exact={exact!r}")

        kinds = ['symmetric', 'lower', 'upper']

        ns_exact = [1, 2, 5, 18, 19, 34]
        if is_numpy(xp):
            ns_exact += [35, 50]
        for n in ns_exact:
            for kind in kinds:
                check_invpascal(n, kind, True)

        ns_inexact = [1, 2, 5, 18] if flt_dt == xp.float64 else [1, 2, 5, 8]
        for n in ns_inexact:
            for kind in kinds:
                check_invpascal(n, kind, False)

    def test_empty_and_errors(self, xp):
        flt_dt = xpx.default_dtype(xp)
        device = xp_device(xp.asarray(0))
        for kind in ('symmetric', 'lower', 'upper'):
            xp_assert_equal(invpascal(0, kind=kind, xp=xp, device=device),
                            xp.empty((0, 0), dtype=xp.int64, device=device))
            xp_assert_equal(
                invpascal(0, kind=kind, exact=False, xp=xp, device=device),
                xp.empty((0, 0), dtype=flt_dt, device=device),
            )
            if not is_numpy(xp):
                with pytest.raises(ValueError, match="object dtype"):
                    invpascal(35, kind=kind, exact=True, xp=xp)
        res = invpascal(4, kind='lower', xp=xp, device=device)
        assert xp_device(res) == device


@make_xp_test_case(dft)
class TestDft:
    @pytest.mark.parametrize("scale, norm", [(None, "backward"), ("n", "forward"),
                                            ("sqrtn", "ortho")])
    def test_basic(self, xp, scale, norm):
        n = 8
        dtype = xpx.default_dtype(xp, "complex floating")
        expected = xp.asarray(fft(eye(n), axis=0, norm=norm), dtype=dtype)
        m = dft(n, scale, xp=xp)
        xp_assert_close(m, expected, atol=1e-14)

    def test_empty(self, xp):
        dtype = xpx.default_dtype(xp, "complex floating")
        xp_assert_equal(dft(0, xp=xp), xp.empty((0, 0), dtype=dtype))


@make_xp_test_case(fiedler)
@pytest.mark.parametrize('dtype', ["float32", "float64"])
def test_fiedler(xp, dtype):
    dtype = getattr(xp, dtype)
    f = fiedler(xp.asarray([], dtype=dtype))
    assert xp_size(f) == 0
    assert f.shape == (0, 0)
    assert f.dtype == dtype

    f = fiedler(xp.asarray([123.], dtype=dtype))
    xp_assert_equal(f, xp.asarray([[0.]], dtype=dtype))

    f = fiedler(xp.arange(1, 7, dtype=dtype))
    des = xp.asarray([[0, 1, 2, 3, 4, 5],
                      [1, 0, 1, 2, 3, 4],
                      [2, 1, 0, 1, 2, 3],
                      [3, 2, 1, 0, 1, 2],
                      [4, 3, 2, 1, 0, 1],
                      [5, 4, 3, 2, 1, 0]], dtype=dtype)
    xp_assert_equal(f, des)


@make_xp_test_case(fiedler_companion)
class TestFiedlerCompanion:

    def test_small(self, xp):
        xp_assert_equal(fiedler_companion(xp.asarray([])), xp.asarray([]))
        for a in [xp.asarray(1., dtype=xp.float32),
                  xp.asarray([1.], dtype=xp.float32)]:
            fc = fiedler_companion(a)
            xp_assert_equal(fc, xp.empty((0, 0), dtype=xp.float32))
        fc = fiedler_companion(xp.asarray([1., 2.]))
        xp_assert_equal(fc, xp.asarray([[-2.]]))
        xp_assert_equal(fiedler_companion(xp.ones((2, 0))), xp.empty((2, 0)))
        xp_assert_equal(fiedler_companion(xp.ones((2, 1))), xp.empty((2, 0, 0)))

    def test_zero_leading_coefficient(self, xp):
        nan = xp.nan
        cases = [
            (xp.asarray([0., 1.]), xp.asarray([[nan]])),
            (xp.asarray([[1., 2., 3., 4.], [0., 5., 6., 7.]]),
             xp.asarray([[[-2., -3., 1.], [1., 0., 0.], [0., -4., 0.]],
                         [[nan, nan, 1.], [1., 0., 0.], [0., nan, 0.]]])),
        ]
        for a, expected in cases:
            if is_lazy_array(a):
                xp_assert_equal(fiedler_companion(a), expected)
            else:
                with pytest.raises(ValueError, match="Leading coefficient is zero"):
                    fiedler_companion(a)

    @pytest.mark.parametrize('dtype', ["float32", "float64"])
    def test_basic(self, xp, dtype):
        dtype = getattr(xp, dtype)
        fc = fiedler_companion(xp.asarray([[2., 3., 4.], [1., 2., 3.]], dtype=dtype))
        expected = xp.asarray([[[-1.5, -2.], [1., 0.]],
                               [[-2., -3.], [1., 0.]]], dtype=dtype)
        xp_assert_equal(fc, expected)

        a = xp.asarray([2., 4., 6., 8., 10., 12., 14.], dtype=dtype)
        expected = xp.asarray([[-2., -3., 1., 0., 0., 0.],
                               [1., 0., 0., 0., 0., 0.],
                               [0., -4., 0., -5., 1., 0.],
                               [0., 1., 0., 0., 0., 0.],
                               [0., 0., 0., -6., 0., -7.],
                               [0., 0., 0., 1., 0., 0.]], dtype=dtype)
        xp_assert_equal(fiedler_companion(a), expected)

    @pytest.mark.parametrize('dtype', ["complex64", "complex128"])
    def test_complex(self, xp, dtype):
        dtype = getattr(xp, dtype)
        fc = fiedler_companion(xp.asarray([1j, 2, 3j, 4], dtype=dtype))
        expected = xp.asarray([[2j, -3, 1], [1, 0, 0], [0, 4j, 0]], dtype=dtype)
        xp_assert_equal(fc, expected)

    def test_integer(self, xp):
        # Integer input gives the default floating-point type.
        fc = fiedler_companion(xp.asarray([2, 3, 4, 5]))
        expected = xp.asarray([[-1.5, -2., 1.], [1., 0., 0.], [0., -2.5, 0.]])
        xp_assert_equal(fc, expected)

    def test_list(self):
        fc = fiedler_companion([1e-12, 2., 3.])
        assert_array_almost_equal(fc, companion([1e-12, 2., 3.]))
        fc = fiedler_companion([1., -16., 86., -176., 105.])
        assert_array_almost_equal(eigvals(fc),
                                  np.array([7., 5., 3., 1.]))


@make_xp_test_case(convolution_matrix)
class TestConvolutionMatrix:
    """
    Test convolution_matrix vs. numpy.convolve for various parameters.
    """

    def create_vector(self, n, cpx):
        """Make a complex or real test vector of length n."""
        x = np.linspace(-2.5, 2.2, n)
        if cpx:
            x = x + 1j*np.linspace(-1.5, 3.1, n)
        return x

    def test_bad_n(self, xp):
        # n must be a positive integer
        with pytest.raises(ValueError, match='n must be an integer not less than 1'):
            convolution_matrix(xp.asarray([1, 2, 3]), 0)

    def test_empty_first_arg(self, xp):
        # first arg must have at least one value
        with pytest.raises(ValueError, match=r'len\(a\)'):
            convolution_matrix(xp.asarray([]), 4)

    def test_bad_mode(self, xp):
        # mode must be in ('full', 'valid', 'same')
        with pytest.raises(ValueError, match='mode.*must be one of'):
            convolution_matrix(xp.asarray((1, 1)), 4, mode='invalid argument')

    @pytest.mark.parametrize('cpx', [
        False,
        pytest.param(True, marks=pytest.mark.skip_xp_backends(
            "dask.array", reason="dask/dask#11883")),
    ])
    @pytest.mark.parametrize('na', [1, 2, 9])
    @pytest.mark.parametrize('nv', [1, 2, 9])
    @pytest.mark.parametrize('mode', [None, 'full', 'valid', 'same'])
    def test_against_numpy_convolve(self, cpx, na, nv, mode, xp):
        a = self.create_vector(na, cpx)
        v = self.create_vector(nv, cpx)
        if mode is None:
            y1 = np.convolve(v, a)
            A = convolution_matrix(xp.asarray(a), nv)
        else:
            y1 = np.convolve(v, a, mode)
            A = convolution_matrix(xp.asarray(a), nv, mode)
        y2 = A @ xp.asarray(v)
        xp_assert_close(y2, xp.asarray(y1))

    def test_array_like(self):
        A = convolution_matrix([-1, 4, -2], 5, mode='same')
        expected = np.asarray([[4, -1, 0, 0, 0],
                               [-2, 4, -1, 0, 0],
                               [0, -2, 4, -1, 0],
                               [0, 0, -2, 4, -1],
                               [0, 0, 0, -2, 4]])
        xp_assert_close(A, expected)


@pytest.mark.parametrize('dtype', [None, 'float32', 'float64'])
@pytest.mark.parametrize('f, args, kwargs', [
    make_xp_pytest_param(circulant, (), {}),
    make_xp_pytest_param(companion, (), {}),
    make_xp_pytest_param(convolution_matrix, (), dict(n=5, mode='full')),
    make_xp_pytest_param(convolution_matrix, (), dict(n=5, mode='valid')),
    make_xp_pytest_param(convolution_matrix, (), dict(n=5, mode='same')),
    make_xp_pytest_param(fiedler, (), {}),
    make_xp_pytest_param(fiedler_companion, (), {}),
    make_xp_pytest_param(hankel, (np.arange(9),), {}),
    make_xp_pytest_param(leslie, (np.arange(9),), {}),
    make_xp_pytest_param(toeplitz, (np.arange(9),), {}),
])
def test_batch(dtype, f, args, kwargs, xp):
    dtype = xpx.default_dtype(xp) if dtype is None else getattr(xp, dtype)
    rng = np.random.default_rng(283592436523456)
    batch_shape = (2, 3)
    m = 10
    A = rng.random(batch_shape + (m,))

    ref = np.asarray([f(a, *args, **kwargs) for a in A.reshape(-1, m)])
    args = [xp.asarray(arg, dtype=dtype) for arg in args]
    res = f(xp.asarray(A, dtype=dtype), *args, **kwargs)

    ref = xp.asarray(ref.reshape(A.shape[:-1] + ref.shape[-2:]), dtype=dtype)
    xp_assert_close(res, ref)

    # test zero-size batch
    batch_shape = (0,)
    A = rng.random(batch_shape + (m,))
    res = f(xp.asarray(A, dtype=dtype), *args, **kwargs)
    ref = xp.empty(batch_shape + ref.shape[-2:], dtype=dtype)
    xp_assert_close(res, ref)


@pytest.mark.parametrize('func, min_val', [
    (hadamard, 1),
    (helmert, 1),
    (hilbert, 0),
    (invhilbert, 0),
    (pascal, 0),
    (invpascal, 0),
    (dft, 0),
    (lambda n: convolution_matrix([1, 2, 3], n), 1),
])
def test_special_matrices_validate_int(func, min_val):
    for bad_n in [1.5, "1"]:
        with pytest.raises(TypeError, match="n must be an integer"):
            func(bad_n)

    for bad_n in [-1, -5]:
        with pytest.raises(ValueError, match="n must be an integer not less than"):
            func(bad_n)

    if min_val == 1:
        with pytest.raises(ValueError, match="n must be an integer not less than 1"):
            func(0)
    else:
        assert func(0).shape == (0, 0)

