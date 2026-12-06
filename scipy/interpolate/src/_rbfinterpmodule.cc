/*
 * Compiled routines for the NumPy backend of `scipy.interpolate.RBFInterpolator`.
 *
 * Every routine that evaluates an RBF takes a `kernel` argument that is either
 * the name of a built-in RBF (str) or a PyCapsule named "double (double)" that
 * holds a user-supplied kernel (the capsule of a `LowLevelCallable`). The
 * built-in kernels are template arguments of the loops so that the compiler can
 * inline them; only user kernels are called through a function pointer.
 *
 * The loops run without the GIL. A user kernel is called without the GIL, too;
 * a ctypes callback that wraps a Python function takes the GIL itself.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <new>
#include <vector>

#include "numpy/arrayobject.h"


extern "C" {
typedef double rbf_kernel_func(double);
}


namespace {

const char KERNEL_SIGNATURE[] = "double (double)";

constexpr double SQRT3 = 1.7320508075688772935274463415059;
constexpr double SQRT5 = 2.2360679774997896964091736687313;


// Built-in kernels, as functions of the scaled distance r = epsilon*|x - y|.
struct Linear {
    static double eval(double r) noexcept { return -r; }
};
struct ThinPlateSpline {
    static double eval(double r) noexcept { return r == 0.0 ? 0.0 : r * r * std::log(r); }
};
struct Cubic {
    static double eval(double r) noexcept { return r * r * r; }
};
struct Quintic {
    static double eval(double r) noexcept { return -(r * r) * (r * r) * r; }
};
struct Multiquadric {
    static double eval(double r) noexcept { return -std::sqrt(r * r + 1.0); }
};
struct InverseMultiquadric {
    static double eval(double r) noexcept { return 1.0 / std::sqrt(r * r + 1.0); }
};
struct InverseQuadratic {
    static double eval(double r) noexcept { return 1.0 / (r * r + 1.0); }
};
struct Gaussian {
    static double eval(double r) noexcept { return std::exp(-(r * r)); }
};
struct Matern1_2 {
    static double eval(double r) noexcept { return std::exp(-r); }
};
struct Matern3_2 {
    static double eval(double r) noexcept {
        const double term = SQRT3 * r;
        return (1.0 + term) * std::exp(-term);
    }
};
struct Matern5_2 {
    static double eval(double r) noexcept {
        const double term = SQRT5 * r;
        return (1.0 + term + 5.0 * (r * r) / 3.0) * std::exp(-term);
    }
};


// Plain function with C calling convention for a built-in kernel, for `_kernel_capsule`.
template <class K>
double kernel_as_function(double r) noexcept { return K::eval(r); }


// The kernels; `User` is a kernel passed in as a function pointer.
enum class KernelId {
    Linear,
    ThinPlateSpline,
    Cubic,
    Quintic,
    Multiquadric,
    InverseMultiquadric,
    InverseQuadratic,
    Gaussian,
    Matern1_2,
    Matern3_2,
    Matern5_2,
    User
};


constexpr int NUM_BUILTIN_KERNELS = static_cast<int>(KernelId::User);


struct BuiltinKernel {
    const char *name;
    KernelId id;
};


// The names of the built-in kernels; the order of the rows does not matter.
constexpr BuiltinKernel BUILTIN_KERNELS[] = {
    {"linear", KernelId::Linear},
    {"thin_plate_spline", KernelId::ThinPlateSpline},
    {"cubic", KernelId::Cubic},
    {"quintic", KernelId::Quintic},
    {"multiquadric", KernelId::Multiquadric},
    {"inverse_multiquadric", KernelId::InverseMultiquadric},
    {"inverse_quadratic", KernelId::InverseQuadratic},
    {"gaussian", KernelId::Gaussian},
    {"matern1_2", KernelId::Matern1_2},
    {"matern3_2", KernelId::Matern3_2},
    {"matern5_2", KernelId::Matern5_2},
};


// True if `BUILTIN_KERNELS` names every built-in kernel exactly once.
constexpr bool names_each_builtin_once()
{
    bool seen[NUM_BUILTIN_KERNELS] = {};
    int count = 0;
    for (const BuiltinKernel &row : BUILTIN_KERNELS) {
        const int i = static_cast<int>(row.id);
        if (i < 0 || i >= NUM_BUILTIN_KERNELS || seen[i]) { return false; }
        seen[i] = true;
        count++;
    }
    return count == NUM_BUILTIN_KERNELS;
}
static_assert(names_each_builtin_once(),
              "BUILTIN_KERNELS must name every built-in kernel exactly once.");


// The `kernel` argument after parsing; `func` is set only for `KernelId::User`.
struct Kernel {
    KernelId id;
    rbf_kernel_func *func;
};


// A built-in kernel as a callable object; the compiler inlines `K::eval`.
template <class K>
struct Inlined {
    double operator()(double r) const noexcept { return K::eval(r); }
    rbf_kernel_func *pointer() const noexcept { return &kernel_as_function<K>; }
};


// A user kernel as a callable object; every call goes through the pointer.
struct ThroughPointer {
    rbf_kernel_func *func;
    double operator()(double r) const { return func(r); }
    rbf_kernel_func *pointer() const noexcept { return func; }
};


/*
 * Call `f` once, with the callable object for the kernel `k`.
 *
 * The switch runs once per call of a module function, not once per matrix entry:
 * every case calls its own instantiation of `f`, so the loops inside `f` see a
 * built-in kernel as a type and inline it. Only `KernelId::User` loops call
 * through a function pointer. There is no `default`, so that -Wswitch reports a
 * `KernelId` without a case.
 */
template <class F>
void with_kernel(const Kernel &k, F &&f)
{
    switch (k.id) {
        case KernelId::Linear:              f(Inlined<Linear>{});              break;
        case KernelId::ThinPlateSpline:     f(Inlined<ThinPlateSpline>{});     break;
        case KernelId::Cubic:               f(Inlined<Cubic>{});               break;
        case KernelId::Quintic:             f(Inlined<Quintic>{});             break;
        case KernelId::Multiquadric:        f(Inlined<Multiquadric>{});        break;
        case KernelId::InverseMultiquadric: f(Inlined<InverseMultiquadric>{}); break;
        case KernelId::InverseQuadratic:    f(Inlined<InverseQuadratic>{});    break;
        case KernelId::Gaussian:            f(Inlined<Gaussian>{});            break;
        case KernelId::Matern1_2:           f(Inlined<Matern1_2>{});           break;
        case KernelId::Matern3_2:           f(Inlined<Matern3_2>{});           break;
        case KernelId::Matern5_2:           f(Inlined<Matern5_2>{});           break;
        case KernelId::User:                f(ThroughPointer{k.func});         break;
    }
}


/*
 * "O&" converter for the `kernel` argument: the name of a built-in kernel (str)
 * or a capsule. Names are looked up only here; past argument parsing, a kernel
 * is a `Kernel`.
 */
int kernel_converter(PyObject *obj, void *out)
{
    Kernel *k = static_cast<Kernel *>(out);
    if (PyUnicode_Check(obj)) {
        const char *name = PyUnicode_AsUTF8(obj);
        if (name == NULL) { return 0; }
        for (const BuiltinKernel &row : BUILTIN_KERNELS) {
            if (std::strcmp(name, row.name) == 0) {
                k->id = row.id;
                k->func = nullptr;
                return 1;
            }
        }
        PyErr_Format(PyExc_ValueError, "Unknown RBF kernel '%s'.", name);
        return 0;
    }
    if (PyCapsule_CheckExact(obj)) {
        // Sets ValueError if the capsule has another signature.
        void *ptr = PyCapsule_GetPointer(obj, KERNEL_SIGNATURE);
        if (ptr == NULL) { return 0; }
        k->id = KernelId::User;
        k->func = reinterpret_cast<rbf_kernel_func *>(ptr);
        return 1;
    }
    PyErr_SetString(PyExc_TypeError,
                    "`kernel` must be the name of a built-in RBF or a PyCapsule "
                    "with signature \"double (double)\".");
    return 0;
}


struct ArrayDeleter {
    void operator()(PyArrayObject *p) const noexcept { Py_XDECREF(p); }
};


/*
 * Owning reference to a NumPy array; `release()` hands the reference over, e.g. to
 * the "N" format of Py_BuildValue.
 */
using OwnedArray = std::unique_ptr<PyArrayObject, ArrayDeleter>;


/*
 * `obj` as an aligned, C-contiguous, native-endian array of `typenum` with `ndim`
 * dimensions. Copies only when needed; casts only when the cast is safe.
 */
OwnedArray as_c_array(PyObject *obj, int typenum, int ndim, const char *name)
{
    OwnedArray arr(reinterpret_cast<PyArrayObject *>(
        PyArray_FROMANY(obj, typenum, 0, 0, NPY_ARRAY_IN_ARRAY)));
    if (arr && PyArray_NDIM(arr.get()) != ndim) {
        PyErr_Format(PyExc_ValueError, "`%s` must be a %d-D array, got %d-D.",
                     name, ndim, PyArray_NDIM(arr.get()));
        arr.reset();
    }
    return arr;
}


inline const double *f64_data(const OwnedArray &a)
{
    return static_cast<const double *>(PyArray_DATA(a.get()));
}


inline double *f64_data_mut(const OwnedArray &a)
{
    return static_cast<double *>(PyArray_DATA(a.get()));
}


// `a.shape[axis]`.
inline npy_intp shape_at(const OwnedArray &a, int axis) { return PyArray_DIM(a.get(), axis); }


// Releases the GIL for its lifetime; restores it during unwinding as well.
class GILRelease {
  public:
    GILRelease() noexcept : state_(PyEval_SaveThread()) {}
    ~GILRelease() { PyEval_RestoreThread(state_); }
    GILRelease(const GILRelease &) = delete;
    GILRelease &operator=(const GILRelease &) = delete;
  private:
    PyThreadState *state_;
};


// Euclidean distance between the `n`-vectors at `a` and `b`.
inline double distance(const double *a, const double *b, npy_intp n) noexcept
{
    double s = 0.0;
    for (npy_intp k = 0; k < n; k++) {
        const double t = a[k] - b[k];
        s += t * t;
    }
    return std::sqrt(s);
}


// The monomial with exponents `pw` evaluated at the `n`-vector at `x`.
inline double monomial(const double *x, const int64_t *pw, npy_intp n) noexcept
{
    double v = 1.0;
    for (npy_intp k = 0; k < n; k++) {
        v *= std::pow(x[k], pw[k]);
    }
    return v;
}


/*
 * out[i*rs + j*cs] = kern(|x_i - x_j|) for the `p` rows of the C-contiguous (p, n)
 * array `x`; `kern` is a callable object from `with_kernel`. The strides pick C
 * (rs=p, cs=1) or Fortran (rs=1, cs=ld) order.
 */
template <class K>
void kernel_matrix(K kern, const double *x, npy_intp p, npy_intp n,
                   double *out, npy_intp rs, npy_intp cs)
{
    for (npy_intp i = 0; i < p; i++) {
        const double *xi = x + i * n;
        for (npy_intp j = 0; j <= i; j++) {
            const double v = kern(distance(xi, x + j * n, n));
            out[i * rs + j * cs] = v;
            out[j * rs + i * cs] = v;
        }
    }
}


// The (q, n) array `x` scaled by `epsilon`, C order.
std::vector<double> scaled(const double *x, npy_intp q, npy_intp n, double epsilon)
{
    std::vector<double> out(static_cast<size_t>(q * n));
    for (npy_intp i = 0; i < q * n; i++) { out[i] = x[i] * epsilon; }
    return out;
}


// The (q, n) array `x` shifted and scaled column-wise, C order.
std::vector<double> normalized(const double *x, npy_intp q, npy_intp n,
                               const double *shift, const double *scale)
{
    std::vector<double> out(static_cast<size_t>(q * n));
    for (npy_intp i = 0; i < q; i++) {
        for (npy_intp k = 0; k < n; k++) {
            out[i * n + k] = (x[i * n + k] - shift[k]) / scale[k];
        }
    }
    return out;
}


// Translate the C++ exception being handled into a Python exception; call from `catch`.
PyObject *set_cpp_error()
{
    try {
        throw;
    } catch (const std::bad_alloc &) {
        return PyErr_NoMemory();
    } catch (...) {
        PyErr_SetString(PyExc_SystemError, "Unexpected C++ exception in _rbfinterp_cpp.");
        return NULL;
    }
}


PyDoc_STRVAR(doc_kernel_matrix, R"""(_kernel_matrix(x, kernel)

Return the RBFs with centers at `x`, evaluated at `x`.

Parameters
----------
x : (P, N) float ndarray
    Points.
kernel : str or PyCapsule
    Name of a built-in RBF, or a capsule with signature "double (double)".

Returns
-------
(P, P) float ndarray
)""");


PyObject *py_kernel_matrix(PyObject *Py_UNUSED(self), PyObject *args)
{
    PyObject *x_obj;
    Kernel kernel = {KernelId::Linear, nullptr};
    if (!PyArg_ParseTuple(args, "OO&", &x_obj, kernel_converter, &kernel)) {
        return NULL;
    }
    OwnedArray x = as_c_array(x_obj, NPY_DOUBLE, 2, "x");
    if (!x) { return NULL; }
    const npy_intp p = shape_at(x, 0), n = shape_at(x, 1);

    npy_intp dims[2] = {p, p};
    OwnedArray out(reinterpret_cast<PyArrayObject *>(PyArray_EMPTY(2, dims, NPY_DOUBLE, 0)));
    if (!out) { return NULL; }

    const double *xd = f64_data(x);
    double *od = f64_data_mut(out);
    try {
        GILRelease nogil;
        with_kernel(kernel, [&](auto kern) { kernel_matrix(kern, xd, p, n, od, p, 1); });
    } catch (...) {
        return set_cpp_error();
    }
    return reinterpret_cast<PyObject *>(out.release());
}


PyDoc_STRVAR(doc_polynomial_matrix, R"""(_polynomial_matrix(x, powers)

Return the monomials with exponents from `powers`, evaluated at `x`.

Parameters
----------
x : (Q, N) float ndarray
    Points.
powers : (R, N) int ndarray
    The exponents for each monomial.

Returns
-------
(Q, R) float ndarray
)""");


PyObject *py_polynomial_matrix(PyObject *Py_UNUSED(self), PyObject *args)
{
    PyObject *x_obj, *powers_obj;
    if (!PyArg_ParseTuple(args, "OO", &x_obj, &powers_obj)) { return NULL; }
    OwnedArray x = as_c_array(x_obj, NPY_DOUBLE, 2, "x");
    if (!x) { return NULL; }
    OwnedArray powers = as_c_array(powers_obj, NPY_INT64, 2, "powers");
    if (!powers) { return NULL; }
    const npy_intp q = shape_at(x, 0), n = shape_at(x, 1), r = shape_at(powers, 0);
    if (r > 0 && shape_at(powers, 1) != n) {
        PyErr_SetString(PyExc_ValueError, "`x` and `powers` must have the same number of columns.");
        return NULL;
    }

    npy_intp dims[2] = {q, r};
    OwnedArray out(reinterpret_cast<PyArrayObject *>(PyArray_EMPTY(2, dims, NPY_DOUBLE, 0)));
    if (!out) { return NULL; }

    const double *xd = f64_data(x);
    const int64_t *pd = static_cast<const int64_t *>(PyArray_DATA(powers.get()));
    double *od = f64_data_mut(out);
    {
        GILRelease nogil;
        for (npy_intp i = 0; i < q; i++) {
            for (npy_intp k = 0; k < r; k++) {
                od[i * r + k] = monomial(xd + i * n, pd + k * n, n);
            }
        }
    }
    return reinterpret_cast<PyObject *>(out.release());
}


PyDoc_STRVAR(doc_build_system, R"""(_build_system(y, d, smoothing, kernel, epsilon, powers)

Build the system used to solve for the RBF interpolant coefficients.

Parameters
----------
y : (P, N) float ndarray
    Data point coordinates.
d : (P, S) float ndarray
    Data values at `y`.
smoothing : (P,) float ndarray
    Smoothing parameter for each data point.
kernel : str or PyCapsule
    Name of a built-in RBF, or a capsule with signature "double (double)".
epsilon : float
    Shape parameter.
powers : (R, N) int ndarray
    The exponents for each monomial in the polynomial.

Returns
-------
lhs : (P + R, P + R) float ndarray, Fortran order
    Left-hand side matrix.
rhs : (P + R, S) float ndarray, Fortran order
    Right-hand side matrix.
shift : (N,) float ndarray
    Domain shift used to create the polynomial matrix.
scale : (N,) float ndarray
    Domain scaling used to create the polynomial matrix.
)""");


PyObject *py_build_system(PyObject *Py_UNUSED(self), PyObject *args)
{
    PyObject *y_obj, *d_obj, *smoothing_obj, *powers_obj;
    Kernel kernel = {KernelId::Linear, nullptr};
    double epsilon;
    if (!PyArg_ParseTuple(args, "OOOO&dO", &y_obj, &d_obj, &smoothing_obj,
                          kernel_converter, &kernel, &epsilon, &powers_obj)) {
        return NULL;
    }
    OwnedArray y = as_c_array(y_obj, NPY_DOUBLE, 2, "y");
    if (!y) { return NULL; }
    OwnedArray d = as_c_array(d_obj, NPY_DOUBLE, 2, "d");
    if (!d) { return NULL; }
    OwnedArray smoothing = as_c_array(smoothing_obj, NPY_DOUBLE, 1, "smoothing");
    if (!smoothing) { return NULL; }
    OwnedArray powers = as_c_array(powers_obj, NPY_INT64, 2, "powers");
    if (!powers) { return NULL; }

    const npy_intp p = shape_at(y, 0), n = shape_at(y, 1);
    const npy_intp s = shape_at(d, 1), r = shape_at(powers, 0);
    if (shape_at(d, 0) != p || shape_at(smoothing, 0) != p) {
        PyErr_SetString(PyExc_ValueError,
                        "`y`, `d` and `smoothing` must have the same number of rows.");
        return NULL;
    }
    if (r > 0 && shape_at(powers, 1) != n) {
        PyErr_SetString(PyExc_ValueError, "`y` and `powers` must have the same number of columns.");
        return NULL;
    }

    const npy_intp m = p + r;
    npy_intp lhs_dims[2] = {m, m}, rhs_dims[2] = {m, s}, vec_dims[1] = {n};
    OwnedArray lhs(reinterpret_cast<PyArrayObject *>(PyArray_EMPTY(2, lhs_dims, NPY_DOUBLE, 1)));
    if (!lhs) { return NULL; }
    OwnedArray rhs(reinterpret_cast<PyArrayObject *>(PyArray_EMPTY(2, rhs_dims, NPY_DOUBLE, 1)));
    if (!rhs) { return NULL; }
    OwnedArray shift(reinterpret_cast<PyArrayObject *>(PyArray_EMPTY(1, vec_dims, NPY_DOUBLE, 0)));
    if (!shift) { return NULL; }
    OwnedArray scale(reinterpret_cast<PyArrayObject *>(PyArray_EMPTY(1, vec_dims, NPY_DOUBLE, 0)));
    if (!scale) { return NULL; }

    const double *yd = f64_data(y), *dd = f64_data(d), *sm = f64_data(smoothing);
    const int64_t *pd = static_cast<const int64_t *>(PyArray_DATA(powers.get()));
    double *L = f64_data_mut(lhs), *R = f64_data_mut(rhs);
    double *sh = f64_data_mut(shift), *sc = f64_data_mut(scale);

    // Shift and scale the polynomial domain to [-1, 1]. Like np.min/np.max, a nan
    // in a column propagates to its shift and scale.
    for (npy_intp k = 0; k < n; k++) {
        double lo = p > 0 ? yd[k] : 0.0, hi = lo;
        for (npy_intp i = 1; i < p; i++) {
            const double v = yd[i * n + k];
            if (v < lo || std::isnan(v)) { lo = v; }
            if (v > hi || std::isnan(v)) { hi = v; }
        }
        sh[k] = (hi + lo) / 2.0;
        sc[k] = (hi - lo) / 2.0;
        // A single point, or points that share a coordinate, give zero scale.
        if (sc[k] == 0.0) { sc[k] = 1.0; }
    }

    try {
        const std::vector<double> yeps = scaled(yd, p, n, epsilon);
        const std::vector<double> yhat = normalized(yd, p, n, sh, sc);
        GILRelease nogil;
        // lhs[:p, :p]: the kernel matrix, Fortran order.
        with_kernel(kernel, [&](auto kern) { kernel_matrix(kern, yeps.data(), p, n, L, 1, m); });
        // lhs[:p, p:] and lhs[p:, :p]: the polynomial matrix and its transpose.
        for (npy_intp k = 0; k < r; k++) {
            for (npy_intp i = 0; i < p; i++) {
                const double v = monomial(yhat.data() + i * n, pd + k * n, n);
                L[i + (p + k) * m] = v;
                L[(p + k) + i * m] = v;
            }
        }
        // lhs[p:, p:] = 0
        for (npy_intp b = p; b < m; b++) {
            for (npy_intp a = p; a < m; a++) { L[a + b * m] = 0.0; }
        }
        for (npy_intp i = 0; i < p; i++) { L[i + i * m] += sm[i]; }

        // rhs[:p] = d, rhs[p:] = 0
        for (npy_intp j = 0; j < s; j++) {
            for (npy_intp i = 0; i < p; i++) { R[i + j * m] = dd[i * s + j]; }
            for (npy_intp i = p; i < m; i++) { R[i + j * m] = 0.0; }
        }
    } catch (...) {
        return set_cpp_error();
    }

    return Py_BuildValue("NNNN", lhs.release(), rhs.release(), shift.release(), scale.release());
}


PyDoc_STRVAR(doc_build_evaluation_coefficients, R"""(_build_evaluation_coefficients(x, y, kernel, epsilon, powers, shift, scale)

Construct the coefficients needed to evaluate the RBF.

Parameters
----------
x : (Q, N) float ndarray
    Evaluation point coordinates.
y : (P, N) float ndarray
    Data point coordinates.
kernel : str or PyCapsule
    Name of a built-in RBF, or a capsule with signature "double (double)".
epsilon : float
    Shape parameter.
powers : (R, N) int ndarray
    The exponents for each monomial in the polynomial.
shift : (N,) float ndarray
    Shifts the polynomial domain for numerical stability.
scale : (N,) float ndarray
    Scales the polynomial domain for numerical stability.

Returns
-------
(Q, P + R) float ndarray
)""");


PyObject *py_build_evaluation_coefficients(PyObject *Py_UNUSED(self), PyObject *args)
{
    PyObject *x_obj, *y_obj, *powers_obj, *shift_obj, *scale_obj;
    Kernel kernel = {KernelId::Linear, nullptr};
    double epsilon;
    if (!PyArg_ParseTuple(args, "OOO&dOOO", &x_obj, &y_obj, kernel_converter, &kernel,
                          &epsilon, &powers_obj, &shift_obj, &scale_obj)) {
        return NULL;
    }
    OwnedArray x = as_c_array(x_obj, NPY_DOUBLE, 2, "x");
    if (!x) { return NULL; }
    OwnedArray y = as_c_array(y_obj, NPY_DOUBLE, 2, "y");
    if (!y) { return NULL; }
    OwnedArray powers = as_c_array(powers_obj, NPY_INT64, 2, "powers");
    if (!powers) { return NULL; }
    OwnedArray shift = as_c_array(shift_obj, NPY_DOUBLE, 1, "shift");
    if (!shift) { return NULL; }
    OwnedArray scale = as_c_array(scale_obj, NPY_DOUBLE, 1, "scale");
    if (!scale) { return NULL; }

    const npy_intp q = shape_at(x, 0), n = shape_at(x, 1);
    const npy_intp p = shape_at(y, 0), r = shape_at(powers, 0);
    if (shape_at(y, 1) != n || shape_at(shift, 0) != n || shape_at(scale, 0) != n
            || (r > 0 && shape_at(powers, 1) != n)) {
        PyErr_SetString(PyExc_ValueError,
                        "`x`, `y`, `powers`, `shift` and `scale` must have the same "
                        "number of columns.");
        return NULL;
    }

    const npy_intp m = p + r;
    npy_intp dims[2] = {q, m};
    OwnedArray out(reinterpret_cast<PyArrayObject *>(PyArray_EMPTY(2, dims, NPY_DOUBLE, 0)));
    if (!out) { return NULL; }

    const double *xd = f64_data(x), *yd = f64_data(y);
    const int64_t *pd = static_cast<const int64_t *>(PyArray_DATA(powers.get()));
    double *od = f64_data_mut(out);

    try {
        const std::vector<double> xeps = scaled(xd, q, n, epsilon);
        const std::vector<double> yeps = scaled(yd, p, n, epsilon);
        const std::vector<double> xhat = normalized(xd, q, n, f64_data(shift), f64_data(scale));
        GILRelease nogil;
        with_kernel(kernel, [&](auto kern) {
            for (npy_intp i = 0; i < q; i++) {
                const double *xi = xeps.data() + i * n;
                double *row = od + i * m;
                for (npy_intp j = 0; j < p; j++) {
                    row[j] = kern(distance(xi, yeps.data() + j * n, n));
                }
            }
        });
        for (npy_intp i = 0; i < q; i++) {
            double *row = od + i * m + p;
            for (npy_intp k = 0; k < r; k++) {
                row[k] = monomial(xhat.data() + i * n, pd + k * n, n);
            }
        }
    } catch (...) {
        return set_cpp_error();
    }
    return reinterpret_cast<PyObject *>(out.release());
}


PyDoc_STRVAR(doc_kernel_capsule, R"""(_kernel_capsule(name)

Return a built-in RBF as a PyCapsule with signature "double (double)".

The capsule can be wrapped in a `scipy.LowLevelCallable`; it exists to test
the code path for user-supplied kernels with compiled code.
)""");


PyObject *py_kernel_capsule(PyObject *Py_UNUSED(self), PyObject *args)
{
    Kernel kernel = {KernelId::Linear, nullptr};
    if (!PyArg_ParseTuple(args, "O&", kernel_converter, &kernel)) { return NULL; }
    rbf_kernel_func *func = nullptr;
    with_kernel(kernel, [&](auto kern) { func = kern.pointer(); });
    return PyCapsule_New(reinterpret_cast<void *>(func), KERNEL_SIGNATURE, NULL);
}


PyMethodDef rbfinterp_methods[] = {
    {"_kernel_matrix", py_kernel_matrix, METH_VARARGS, doc_kernel_matrix},
    {"_polynomial_matrix", py_polynomial_matrix, METH_VARARGS, doc_polynomial_matrix},
    {"_build_system", py_build_system, METH_VARARGS, doc_build_system},
    {"_build_evaluation_coefficients", py_build_evaluation_coefficients, METH_VARARGS,
     doc_build_evaluation_coefficients},
    {"_kernel_capsule", py_kernel_capsule, METH_VARARGS, doc_kernel_capsule},
    {NULL, NULL, 0, NULL}
};


int rbfinterp_module_exec(PyObject *Py_UNUSED(module))
{
    if (_import_array() < 0) { return -1; }
    return 0;
}


PyModuleDef_Slot rbfinterp_module_slots[] = {
    {Py_mod_exec, (void *)rbfinterp_module_exec},
    {Py_mod_multiple_interpreters, Py_MOD_PER_INTERPRETER_GIL_SUPPORTED},
#if PY_VERSION_HEX >= 0x030d00f0  // Python 3.13+
    {Py_mod_gil, Py_MOD_GIL_NOT_USED},
#endif
    {0, NULL}
};


// Designated initializers require C++20; MSVC /std:c++17 rejects them.
PyModuleDef rbfinterp_module = {
    PyModuleDef_HEAD_INIT,                /* m_base */
    "_rbfinterp_cpp",                     /* m_name */
    NULL,                                 /* m_doc */
    0,                                    /* m_size */
    rbfinterp_methods,                    /* m_methods */
    rbfinterp_module_slots,               /* m_slots */
    NULL,                                 /* m_traverse */
    NULL,                                 /* m_clear */
    NULL                                  /* m_free */
};

}  // namespace


PyMODINIT_FUNC
PyInit__rbfinterp_cpp(void)
{
    return PyModuleDef_Init(&rbfinterp_module);
}
