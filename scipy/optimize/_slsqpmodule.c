#define PY_SSIZE_T_CLEAN
#include "Python.h"
#include "numpy/arrayobject.h"

#define PYERR(errobj,message) {PyErr_SetString(errobj,message); return NULL;}
static PyObject* slsqp_error;

#include <math.h>
#include "src/slsqp.h"
#include "scipy_blas_defines.h"

// A simple destructor for buffer attached to a NumPy array via a capsule.
static void
capsule_destructor(PyObject *capsule) {
    void *ptr = PyCapsule_GetPointer(capsule, NULL);
    PyMem_RawFree(ptr);
}


static PyObject*
nnls(PyObject* Py_UNUSED(dummy), PyObject* args) {

    int64_t maxiter;
    int64_t info = 0;
    Py_ssize_t maxiter_input;
    PyArrayObject* ap_A=NULL;
    PyArrayObject* ap_b=NULL;
    double* buffer;
    double rnorm;

    // Get the input array
    if (!PyArg_ParseTuple(args,
                         ("O!O!n"),
                         &PyArray_Type, (PyObject **)&ap_A,
                         &PyArray_Type, (PyObject **)&ap_b,
                         &maxiter_input)
        )
    {
        return NULL;
    }

    maxiter = (int64_t)maxiter_input;

    // Check for dtype compatibility
    if ((PyArray_TYPE(ap_A) != NPY_FLOAT64) || (PyArray_TYPE(ap_b) != NPY_FLOAT64))
    {
        PYERR(slsqp_error, "Inputs to nnls must be of type numpy.float64.");
    }

    int ndim = PyArray_NDIM(ap_A);              // Number of dimensions
    if (ndim != 2)
    {
        PYERR(slsqp_error, "Input array A must be 2D.");
    }
    npy_intp* shape = PyArray_SHAPE(ap_A);       // Array shape
    npy_intp m = shape[0];                       // Number of rows
    npy_intp n = shape[1];                       // Number of columns

    int ndim_b = PyArray_NDIM(ap_b);             // Number of dimensions
    npy_intp* shape_b = PyArray_SHAPE(ap_b);     // Array shape
    if (ndim_b == 1)
    {
        if (shape_b[0] != m)
        {
            PYERR(slsqp_error, "Input array b must have the same number of rows as A.");
        }
    } else if (ndim_b == 2) {
        if (shape_b[0] != m)
        {
            PYERR(slsqp_error, "Input array b must have the same number of rows as A.");
        }
        if (shape_b[1] != 1)
        {
            PYERR(slsqp_error, "Input array b must have only one column.");
        }
    } else {
        PYERR(slsqp_error, "Input array b must be 1D or 2D with one column.");
    }

    // Allocate memory for the algorithm,
    // A is m x n, b is m, x is n, w is n, zz is m
    // total m*(n+2) + 2*n
    //indices is n
    buffer = PyMem_RawMalloc((m*(n+2) + 3*n)*sizeof(double));
    if (buffer == NULL)
    {
        PYERR(slsqp_error, "Memory allocation failed.");
    }
    CBLAS_INT *indices = PyMem_RawMalloc(n*sizeof(CBLAS_INT));
    if (indices == NULL)
    {
        PyMem_RawFree(buffer);
        PYERR(slsqp_error, "Memory allocation failed.");
    }

    double* x = &buffer[0];                 // Solution vector x (n)
    double* a = &buffer[n];                 // Matrix A (m x n)
    double* b = &buffer[n*m + n];           // Vector b (m)
    double* w = &buffer[(n+1)*m + n];       // Vector w (n)
    double* zz = &buffer[(n+1)*m + 2*n];    // Vector zz (m)

    npy_intp* restrict strides = PyArray_STRIDES(ap_A);
    double* restrict data_A = (double *)PyArray_DATA(ap_A);
    npy_intp* restrict stride_b = PyArray_STRIDES(ap_b);
    // If b is 2D then pick the stride of the first dimension
    npy_intp rc_stride = (ndim_b == 1 ? stride_b[0] : stride_b[1]);
    double* restrict data_b = (double *)PyArray_DATA(ap_b);

    // Copy the data from the numpy array
    for (npy_intp j = 0; j < n; j++) {
        for (npy_intp i = 0; i < m; i++) {
            a[i + j*m] = data_A[(j*strides[1] + i*strides[0])/sizeof(double)];
        }
    }
    for (npy_intp i = 0; i < m; i++)
    {
        b[i] = data_b[(i * rc_stride)/sizeof(double)];
    }

    // Call nnls
    __nnls((CBLAS_INT)m, (CBLAS_INT)n, a, b, x, w, zz, indices, maxiter, &rnorm, &info);
    // x is the first n elements of buffer, shrink buffer to n elements
    PyMem_RawFree(indices);
    double* mem_ret = PyMem_RawRealloc(buffer, n*sizeof(double));
    // Very unlikely, but just in case
    if (mem_ret == NULL)
    {
        PyMem_RawFree(buffer);
        PYERR(slsqp_error, "scipy.optimize._slsqplib: Memory reallocation failed.");
    }

    npy_intp shape_ret[1] = {n};
    PyArrayObject* ap_ret = (PyArrayObject*)PyArray_SimpleNewFromData(1, shape_ret, NPY_FLOAT64, mem_ret);
    if (ap_ret == NULL) {
        PyMem_RawFree(mem_ret);
        PYERR(slsqp_error, "scipy.optimize._slsqplib: Failed to create numpy array from data.");
    }

    // Attach the buffer to a capsule
    PyObject* capsule = PyCapsule_New(mem_ret, NULL, capsule_destructor);
    if (capsule == NULL) {
        Py_DECREF(ap_ret);
        PyMem_RawFree(mem_ret);
        PYERR(slsqp_error, "scipy.optimize._slsqplib: Failed to create capsule.");
    }

    PyArray_SetBaseObject((PyArrayObject *)ap_ret, capsule);

    // Return the result
    return Py_BuildValue("Ndn", PyArray_Return(ap_ret), rnorm, (Py_ssize_t)info);

}


static PyObject*
slsqp(PyObject* Py_UNUSED(dummy), PyObject* args)
{
    PyArrayObject *ap_gradx=NULL, *ap_C=NULL, *ap_d=NULL, *ap_mult=NULL;
    PyArrayObject *ap_sol =NULL, *ap_xl=NULL, *ap_xu=NULL, *ap_buffer=NULL;
    PyArrayObject* ap_indices=NULL;
    PyObject* input_dict = NULL;
    double funx;
    struct SLSQP_vars Vars;

    // The Python input should provide with a dictionary that maps to the struct
    // SLSQP_vars. Necessary fields that would make the algorithm change
    // behavior are m, meq, n, acc, maxiter, and mode. The rest can be left as zero.
    // Changing values mid run is not recommended as they hold the internal state
    // of the algorithm.
    // The reason why they are returned is to make the algorithm stateless.

    // The required arrays C, d, x, xl, xu, gradx, sol are passed as numpy arrays.
    // The remaining arrays are going to be allocated in the buffer.

    if (!PyArg_ParseTuple(args, "O!dO!O!O!O!O!O!O!O!O!",
                          &PyDict_Type, (PyObject **)&input_dict,
                          &funx,
                          &PyArray_Type, (PyObject **)&ap_gradx,
                          &PyArray_Type, (PyObject **)&ap_C,
                          &PyArray_Type, (PyObject **)&ap_d,
                          &PyArray_Type, (PyObject **)&ap_sol,
                          &PyArray_Type, (PyObject **)&ap_mult,
                          &PyArray_Type, (PyObject **)&ap_xl,
                          &PyArray_Type, (PyObject **)&ap_xu,
                          &PyArray_Type, (PyObject **)&ap_buffer,
                          &PyArray_Type, (PyObject **)&ap_indices))
    {
        return NULL;
    }

    // Some helper x macros to pack and unpack the SLSQP_vars struct and
    // the Python dictionary.

    #define STRUCT_DOUBLE_FIELD_NAMES X(acc) X(alpha) X(f0) X(gs) X(h1) X(h2) X(h3) X(h4) X(t) X(t0) X(tol)
    #define STRUCT_INT_FIELD_NAMES X(exact) X(inconsistent) X(reset) X(iter) X(itermax) X(line) X(m) X(meq) X(mode) X(n)
    #define STRUCT_FIELD_NAMES STRUCT_INT_FIELD_NAMES STRUCT_DOUBLE_FIELD_NAMES

    // Parse the dictionary, if the field is not found, raise an error.
    // Do it separately for doubles and ints.
    // Initialize the struct that will be populated from dict with zeros
    #define X(name) Vars.name = 0;
    STRUCT_FIELD_NAMES
    #undef X

    // PyDict_GetItemString returns a borrowed reference.
    #define X(name) \
        PyObject* name##_obj = PyDict_GetItemString(input_dict, #name); \
        if (!name##_obj) { PYERR(slsqp_error, #name " not found in the dictionary."); } \
        Vars.name = PyFloat_AsDouble(name##_obj);
    STRUCT_DOUBLE_FIELD_NAMES
    #undef X

    #define X(name) \
        PyObject* name##_obj = PyDict_GetItemString(input_dict, #name); \
        if (!name##_obj) { PYERR(slsqp_error, #name " not found in the dictionary."); } \
        Vars.name = (int64_t)PyLong_AsSsize_t(name##_obj);
        STRUCT_INT_FIELD_NAMES
    #undef X

    int tcode = sizeof(CBLAS_INT) == sizeof(npy_int32) ? NPY_INT32 : NPY_INT64;

    // Basic error checks for the numpy arrays.
    if ((PyArray_TYPE(ap_C) != NPY_FLOAT64) || (PyArray_TYPE(ap_d) != NPY_FLOAT64) ||
        (PyArray_TYPE(ap_gradx) != NPY_FLOAT64) || (PyArray_TYPE(ap_sol) != NPY_FLOAT64) ||
        (PyArray_TYPE(ap_xl) != NPY_FLOAT64) || (PyArray_TYPE(ap_xu) != NPY_FLOAT64) ||
        (PyArray_TYPE(ap_buffer) != NPY_FLOAT64) || (PyArray_TYPE(ap_indices) != tcode))
    {
        PYERR(slsqp_error, "All inputs to slsqp must be of type numpy.float64, "
                           "except \"indices\" which must be of numpy.int32.");
    }

    // Buffer is 1D hence both F and C contiguous, test with either of them.
    if (!PyArray_IS_C_CONTIGUOUS(ap_buffer)) { PYERR(slsqp_error, "Input array buffer must be 1d contiguous."); }

    // Derive the number of variables from the solution vector length.
    int ndim_sol = PyArray_NDIM(ap_sol);
    npy_intp* shape_sol = PyArray_SHAPE(ap_sol);
    int ndim_mult = PyArray_NDIM(ap_mult);
    npy_intp* shape_mult = PyArray_SHAPE(ap_mult);
    int ndim_C = PyArray_NDIM(ap_C);
    int ndim_d = PyArray_NDIM(ap_d);
    int ndim_gradx = PyArray_NDIM(ap_gradx);
    int ndim_xl = PyArray_NDIM(ap_xl);
    int ndim_xu = PyArray_NDIM(ap_xu);

    if (ndim_sol != 1) { PYERR(slsqp_error, "Input array sol must be 1D."); }
    if ((Py_ssize_t)shape_sol[0] != Vars.n) { PYERR(slsqp_error, "Input array \"sol\" must have at least n elements."); }
    if (ndim_mult != 1) { PYERR(slsqp_error, "Input array \"mult\" must be 1D."); }
    if ((Py_ssize_t)shape_mult[0] != 2*Vars.n + Vars.m + 2) { PYERR(slsqp_error, "Input array \"mult\" must have m + 2*n + 2 elements."); }
    if (ndim_C != 2) { PYERR(slsqp_error, "Input array \"C\" must be 2D."); }
    if (ndim_d != 1) { PYERR(slsqp_error, "Input array d must be 1D."); }
    if (ndim_gradx != 1) { PYERR(slsqp_error, "Input array gradx must be 1D."); }
    // gradx is read as a plain C array of n values. The Python code already converts
    // the user's gradient, so this only guards direct calls.
    if ((Py_ssize_t)PyArray_SHAPE(ap_gradx)[0] != Vars.n) { PYERR(slsqp_error, "Input array gradx must have n elements."); }
    if (!PyArray_IS_C_CONTIGUOUS(ap_gradx)) { PYERR(slsqp_error, "Input array gradx must be contiguous."); }
    if (ndim_xl != 1) { PYERR(slsqp_error, "Input array xl must be 1D."); }
    if (ndim_xu != 1) { PYERR(slsqp_error, "Input array xu must be 1D."); }

    double* gradx_data = (double*)PyArray_DATA(ap_gradx);
    double* C_data = (double*)PyArray_DATA(ap_C);
    double* d_data = (double*)PyArray_DATA(ap_d);
    double* restrict sol_data = (double*)PyArray_DATA(ap_sol);
    double* mult_data = (double*)PyArray_DATA(ap_mult);
    double* restrict xl_data = (double*)PyArray_DATA(ap_xl);
    double* restrict xu_data = (double*)PyArray_DATA(ap_xu);
    double* buffer_data = (double*)PyArray_DATA(ap_buffer);
    CBLAS_INT* indices_data = (CBLAS_INT*)PyArray_DATA(ap_indices);

    __slsqp_body(&Vars, &funx, gradx_data, C_data, d_data, sol_data, mult_data, xl_data, xu_data, buffer_data, indices_data);

    // During the intermediate steps, there can be a few ULPs of bound violations,
    // hence we clamp the solution if given, to the finite bound values when mode
    // is 1 or -1.
    if ((Vars.mode == 1) || (Vars.mode == -1))
    {
        Py_ssize_t n = Vars.n;
        for (Py_ssize_t i = 0; i < n; i++)
        {
            if ((!isnan(xl_data[i])) && (sol_data[i] < xl_data[i])) { sol_data[i] = xl_data[i]; }
            else if ((!isnan(xu_data[i])) && (sol_data[i] > xu_data[i])) { sol_data[i] = xu_data[i]; }
        }
    }

    // Map struct variables back to dictionary.
    // Py_XXX_FromXXX returns a new reference, hence needs to be decremented.

    #define X(name) do { \
            PyObject* tmp_##name = PyFloat_FromDouble(Vars.name); \
            if ((!tmp_##name) || (PyDict_SetItemString(input_dict, #name, tmp_##name) < 0)) { \
            Py_XDECREF(tmp_##name); \
            PYERR(slsqp_error, "Setting '" #name "' failed."); \
            } \
            Py_DECREF(tmp_##name); \
        } while (0);
        STRUCT_DOUBLE_FIELD_NAMES
    #undef X

    #define X(name) do { \
            PyObject* tmp_##name = PyLong_FromSsize_t((Py_ssize_t)Vars.name); \
            if ((!tmp_##name) || (PyDict_SetItemString(input_dict, #name, tmp_##name) < 0)) { \
                Py_XDECREF(tmp_##name); \
                PYERR(slsqp_error, "Setting '" #name "' failed."); \
            } \
            Py_DECREF(tmp_##name); \
        } while (0);
        STRUCT_INT_FIELD_NAMES
    #undef X
    #undef STRUCT_FIELD_NAMES
    #undef STRUCT_INT_FIELD_NAMES
    #undef STRUCT_DOUBLE_FIELD_NAMES

    Py_RETURN_NONE;

};


static char doc_nnls[] = (
    "nnls(A, b, maxiter)\n\n"
    "Nonnegative least squares solver.\n\n"
    "Solves the constrained optimization problem ``min ||A x - b||_2`` "
    "subject to ``x >= 0``.\n\n"
    "Parameters\n"
    "----------\n"
    "A : ndarray, shape (m, n)\n"
    "    Coefficient matrix, float64.\n"
    "b : ndarray, shape (m,) or (m, 1)\n"
    "    Right-hand side vector, float64.\n"
    "maxiter : int\n"
    "    Maximum number of iterations.\n\n"
    "Returns\n"
    "-------\n"
    "x : ndarray, shape (n,)\n"
    "    Solution vector.\n"
    "rnorm : float\n"
    "    Residual norm ||A x - b||_2.\n"
    "info : int\n"
    "    Exit status. 0 indicates successful convergence.\n\n"
);


static char doc_slsqp[] = (
    "slsqp(S, funx, gradx, C, d, sol, mult, xl, xu, buffer, indices)\n\n"
    "Sequential Least Squares Programming solver.\n\n"
    "Low-level interface to the SLSQP optimization algorithm. "
    "Performs a single iteration step.\n\n"
    "Parameters\n"
    "----------\n"
    "S : dict\n"
    "    State dictionary containing algorithm parameters and internal state. "
    "Keys include: m (constraints), meq (equality constraints), n (variables), "
    "acc (accuracy), maxiter, mode, and internal state variables. "
    "Modified in-place.\n"
    "funx : float\n"
    "    Current objective function value.\n"
    "gradx : ndarray, shape (n,)\n"
    "    Gradient of objective function at current point, float64.\n"
    "C : ndarray, shape (m, n)\n"
    "    Constraint Jacobian matrix, float64.\n"
    "d : ndarray, shape (m,)\n"
    "    Constraint values, float64.\n"
    "sol : ndarray, shape (n,)\n"
    "    Current solution vector, float64. Modified in-place.\n"
    "mult : ndarray, shape (m + 2*n + 2,)\n"
    "    Lagrange multipliers, float64.\n"
    "xl : ndarray, shape (n,)\n"
    "    Lower bounds on variables, float64. Use NaN for unbounded.\n"
    "xu : ndarray, shape (n,)\n"
    "    Upper bounds on variables, float64. Use NaN for unbounded.\n"
    "buffer : ndarray\n"
    "    Workspace array for internal computations, float64.\n"
    "indices : ndarray\n"
    "    Index array for internal computations, int32.\n\n"
    "Returns\n"
    "-------\n"
    "None\n"
    "    Modifies S and sol in-place.\n\n"
);


// Sentinel terminated method list.
static struct PyMethodDef slsqp_module_methods[] = {
    {"nnls", nnls, METH_VARARGS, doc_nnls},
    {"slsqp", slsqp, METH_VARARGS, doc_slsqp},
    {NULL, NULL, 0, NULL}
};


static int module_exec(PyObject *module) {

    if (_import_array() < 0) { return -1; }

    slsqp_error = PyErr_NewException ("_slsqplib.error", NULL, NULL);
    if (slsqp_error == NULL) { return -1; }

    if (PyModule_AddObject(module, "error", slsqp_error) < 0) {
        Py_DECREF(slsqp_error);
        return -1;
    }
#if Py_GIL_DISABLED
    PyUnstable_Module_SetGIL(module, Py_MOD_GIL_NOT_USED);
#endif
    return 0;
}


static struct PyModuleDef_Slot slsqp_slots[] = {
    {Py_mod_exec, module_exec},
    {Py_mod_multiple_interpreters, Py_MOD_PER_INTERPRETER_GIL_SUPPORTED},
    // signal that this module supports running without an active GIL
    {Py_mod_gil, Py_MOD_GIL_NOT_USED},
    {0, NULL},
};


static struct PyModuleDef moduledef = {
    .m_base = PyModuleDef_HEAD_INIT,
    .m_name = "_slsqplib",
    .m_size = 0,
    .m_methods = slsqp_module_methods,
    .m_slots = slsqp_slots
};



PyMODINIT_FUNC
PyInit__slsqplib(void)
{
    return PyModuleDef_Init(&moduledef);
}
