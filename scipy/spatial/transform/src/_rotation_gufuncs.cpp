// NumPy gufuncs for Rotation kernels.
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <numpy/ndarraytypes.h>
#include <numpy/ufuncobject.h>

#include <cmath>

namespace {

// Signature (4)->(4). Reorders scalar-first quaternions to scalar-last and normalizes them.
template <typename T, bool normalize, bool scalar_first>
void from_quat_kernel(char **args, const npy_intp *dims, const npy_intp *steps, void *) {
    char *in = args[0], *out = args[1];
    // Read in dimensions and strides of the input and output arrays.
    const npy_intp n = dims[0];
    const npy_intp in_quat_stride = steps[0];
    const npy_intp out_quat_stride = steps[1];
    const npy_intp in_component_stride = steps[2];
    const npy_intp out_component_stride = steps[3];
    // Prepare indices for scalar_first and scalar_last quats
    constexpr int x_idx = scalar_first ? 1 : 0, w_idx = scalar_first ? 0 : 3;
    // Loop through the input and reorder / normalize as needed.
    for (npy_intp i = 0; i < n; ++i, in += in_quat_stride, out += out_quat_stride) {
        T x = *reinterpret_cast<T *>(in + x_idx * in_component_stride);
        T y = *reinterpret_cast<T *>(in + (x_idx + 1) * in_component_stride);
        T z = *reinterpret_cast<T *>(in + (x_idx + 2) * in_component_stride);
        T w = *reinterpret_cast<T *>(in + w_idx * in_component_stride);
        T q[4] = {x, y, z, w};
        if constexpr (normalize) {
            T norm = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
            if (norm == 0) {
                PyGILState_STATE state = PyGILState_Ensure();
                PyErr_SetString(PyExc_ValueError, "Found zero norm quaternions in `quat`.");
                PyGILState_Release(state);
                return;
            }
            T inv_norm = 1 / norm;
            for (T &v : q) v *= inv_norm;
        }
        *reinterpret_cast<T *>(out) = q[0];
        *reinterpret_cast<T *>(out + out_component_stride) = q[1];
        *reinterpret_cast<T *>(out + 2 * out_component_stride) = q[2];
        *reinterpret_cast<T *>(out + 3 * out_component_stride) = q[3];
    }
}

template <bool normalize, bool scalar_first>
PyUFuncGenericFunction from_quat_kernels[] = {from_quat_kernel<float, normalize, scalar_first>,
                                              from_quat_kernel<double, normalize, scalar_first>};
void *no_data[] = {nullptr, nullptr};
char from_quat_types[] = {NPY_FLOAT, NPY_FLOAT, NPY_DOUBLE, NPY_DOUBLE};

int add_gufunc(PyObject *module, PyUFuncGenericFunction *kernels, char *types, const char *name,
               const char *signature) {
    PyObject *ufunc = PyUFunc_FromFuncAndDataAndSignature(
        kernels, no_data, types, 2, 1, 1, PyUFunc_None, name, nullptr, 0, signature);
    if (ufunc == nullptr) return -1;
    int res = PyModule_AddObjectRef(module, name, ufunc);
    Py_DECREF(ufunc);
    return res;
}

int module_exec(PyObject *module) {
    if (_import_array() < 0 || _import_umath() < 0) return -1;
    if (add_gufunc(module, from_quat_kernels<true, false>, from_quat_types, "from_quat",
                   "(4)->(4)") < 0 ||
        add_gufunc(module, from_quat_kernels<true, true>, from_quat_types,
                   "from_quat_scalar_first", "(4)->(4)") < 0 ||
        add_gufunc(module, from_quat_kernels<false, true>, from_quat_types,
                   "reorder_scalar_first", "(4)->(4)") < 0)
        return -1;
    return 0;
}

PyModuleDef_Slot slots[] = {
    {Py_mod_exec, reinterpret_cast<void *>(module_exec)},
    {Py_mod_multiple_interpreters, Py_MOD_PER_INTERPRETER_GIL_SUPPORTED},
#if PY_VERSION_HEX >= 0x030d00f0
    {Py_mod_gil, Py_MOD_GIL_NOT_USED},
#endif
    {0, nullptr},
};

PyModuleDef module_def = {PyModuleDef_HEAD_INIT, "_rotation_gufuncs", nullptr, 0, nullptr, slots};

}  // namespace

PyMODINIT_FUNC PyInit__rotation_gufuncs() { return PyModuleDef_Init(&module_def); }
