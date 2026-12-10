// NumPy gufuncs for Rotation kernels.
#include "xsf/numpy.h"

#include <algorithm>
#include <cmath>
#include <iterator>

namespace {

using xsf::numpy::double_1d;
using xsf::numpy::float_1d;

// Signature (4)->(4). Reorders scalar-first quaternions to scalar-last and normalizes them.
template <typename Span, bool normalize, bool scalar_first>
auto from_quat = [](Span in, Span out) {
    using T = typename Span::value_type;
    // Prepare indices for scalar_first and scalar_last quats
    constexpr int x_idx = scalar_first ? 1 : 0, w_idx = scalar_first ? 0 : 3;
    T q[4] = {in(x_idx), in(x_idx + 1), in(x_idx + 2), in(w_idx)};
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
    for (int i = 0; i < 4; ++i) out(i) = q[i];
};

// xsf map_dims template for fixed-size signatures.
template <npy_intp... extents>
void map_fixed_dims(const npy_intp *, npy_intp *new_dims) {
    constexpr npy_intp values[] = {extents...};
    std::copy(std::begin(values), std::end(values), new_dims);
}

template <bool normalize, bool scalar_first>
int register_from_quat(PyObject *module, const char *name) {
    PyObject *ufunc = xsf::numpy::gufunc({from_quat<float_1d, normalize, scalar_first>,
                                          from_quat<double_1d, normalize, scalar_first>},
                                         1, name, nullptr, "(4)->(4)", map_fixed_dims<4, 4>);
    if (ufunc == nullptr) return -1;
    int res = PyModule_AddObjectRef(module, name, ufunc);
    Py_DECREF(ufunc);
    return res;
}

int module_exec(PyObject *module) {
    if (_import_array() < 0 || _import_umath() < 0) return -1;
    if (register_from_quat<true, false>(module, "from_quat") < 0 ||
        register_from_quat<true, true>(module, "from_quat_scalar_first") < 0 ||
        register_from_quat<false, true>(module, "reorder_scalar_first") < 0)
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
