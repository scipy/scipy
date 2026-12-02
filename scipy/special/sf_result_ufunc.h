#pragma once

#include <cfenv>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <new>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "sf_error.h"
#include "sf_result.h"
#include "xsf/numpy.h"

#if NPY_FEATURE_VERSION < NPY_2_0_API_VERSION
#error "sf_result_ufunc.h needs NPY_TARGET_VERSION >= NPY_2_0_API_VERSION for PyUFunc_AddLoopFromSpec"
#endif

namespace sf_result_detail {

/** Characters reserved per value in an error message; holds any formatted value plus ", ". */
inline constexpr size_t input_chars = 32;

/**
 * @brief Write the shortest decimal form of v that reads back as v.
 *
 * @param buf Destination, NUL-terminated on return.
 * @param size Size of buf in bytes; at least input_chars.
 * @param v Value to format.
 * @return Number of characters written, excluding the NUL.
 */
template <class V>
int format_shortest(char *buf, size_t size, V v) {
    if constexpr (std::is_floating_point_v<V>) {
        // Longest "%.*g" output of a double: sign, max_digits10 digits, point, "e-", three exponent digits.
        static_assert(
            std::numeric_limits<V>::max_digits10 + 7 + 2 < input_chars,
            "input_chars must hold the longest formatted value plus \", \" and a NUL"
        );
        int len = 0;
        for (int p = 1; p <= std::numeric_limits<V>::max_digits10; ++p) {
            len = std::snprintf(buf, size, "%.*g", p, static_cast<double>(v));
            if (static_cast<V>(std::strtod(buf, nullptr)) == v) {
                break;
            }
        }
        return len;
    } else {
        // Longest "%lld" output: sign and digits10 + 1 digits.
        static_assert(
            std::numeric_limits<long long>::digits10 + 2 + 2 < input_chars,
            "input_chars must hold the longest formatted value plus \", \" and a NUL"
        );
        return std::snprintf(buf, size, "%lld", static_cast<long long>(v));
    }
}

/**
 * @brief Write a tuple of scalars as a comma separated list.
 *
 * @param buf Destination, NUL-terminated on return.
 * @param size Size of buf in bytes; at least input_chars * sizeof...(Args) + 1.
 * @param in Values to format.
 */
template <class... Args>
void format_inputs(char *buf, size_t size, const std::tuple<Args...> &in) {
    size_t pos = 0;
    buf[0] = '\0';
    std::apply(
        [&](const auto &...v) {
            ((pos += std::snprintf(buf + pos, size - pos, "%s", pos ? ", " : ""),
              pos += format_shortest(buf + pos, size - pos, v)),
             ...);
        },
        in
    );
}

/**
 * @brief Error state shared by all inner-loop calls of one ufunc call.
 *
 * Allocated by get_loop at the start of the call and freed by NumPy at its end.
 *
 * NumPy holds the state as an NpyAuxData pointer, and free_call_state,
 * clone_call_state and strided_loop convert it back with reinterpret_cast.
 * That conversion is defined only while call_state is a standard-layout type
 * whose first member is base; any other layout makes it undefined behaviour.
 */
struct call_state {
    NpyAuxData base;               /**< NumPy auxdata header; must be the first member. */
    PyUFuncGenericFunction loop;   /**< Inner loop of the overload NumPy selected. */
    void *data;                    /**< Data pointer of that inner loop. */
    bool reported[SF_ERROR__LAST]; /**< Error kinds already reported during the call. */
    bool failed;                   /**< A report left a Python exception set. */
};
static_assert(std::is_standard_layout_v<call_state>, "call_state must be standard-layout to cast from NpyAuxData *");
static_assert(offsetof(call_state, base) == 0, "call_state::base must be the first member to cast from NpyAuxData *");
static_assert(SF_ERROR__LAST <= std::numeric_limits<unsigned int>::digits, "every sf_error_t must fit the bit set");

/** State of the ufunc call whose inner loop runs on this thread, or nullptr outside one. */
inline thread_local call_state *current_call = nullptr;

/**
 * @brief Free a call_state.
 *
 * @param aux The call_state, owned by the caller and invalid on return.
 */
inline void free_call_state(NpyAuxData *aux) {
    const std::unique_ptr<call_state> owned{reinterpret_cast<call_state *>(aux)};
}

/**
 * @brief Copy a call_state.
 *
 * @param aux The call_state to copy.
 * @return A new call_state owned by the caller, or nullptr if allocation failed.
 */
inline NpyAuxData *clone_call_state(NpyAuxData *aux) {
    try {
        return &std::make_unique<call_state>(*reinterpret_cast<call_state *>(aux)).release()->base;
    } catch (const std::bad_alloc &) {
        return nullptr;
    }
}

/**
 * @brief ArrayMethod strided loop: run the selected inner loop with its call state current.
 *
 * @param data Operand pointers.
 * @param dims Number of elements in dims[0].
 * @param strides Operand strides.
 * @param aux The call_state of this ufunc call.
 * @return 0 on success, -1 if a report left a Python exception set.
 */
inline int strided_loop(
    PyArrayMethod_Context *, char *const *data, const npy_intp *dims, const npy_intp *strides, NpyAuxData *aux
) {
    auto *call = reinterpret_cast<call_state *>(aux);
    call_state *outer = current_call;
    current_call = call;
    call->loop(const_cast<char **>(data), dims, strides, call->data);
    current_call = outer;
    return call->failed ? -1 : 0;
}

/**
 * @brief ArrayMethod get_loop: allocate the call state for one ufunc call.
 *
 * Finds the overload whose type signature matches the resolved descriptors.
 *
 * @param context Call context; caller is the ufunc.
 * @param out_loop Receives strided_loop.
 * @param out_aux Receives a new call_state, owned by NumPy.
 * @param flags Receives the loop flags.
 * @return 0 on success, -1 with a Python exception set on failure.
 */
inline int get_loop(
    PyArrayMethod_Context *context, int, int, const npy_intp *, PyArrayMethod_StridedLoop **out_loop,
    NpyAuxData **out_aux, NPY_ARRAYMETHOD_FLAGS *flags
) {
    if (context->caller == nullptr || !PyObject_TypeCheck(context->caller, &PyUFunc_Type)) {
        PyErr_SetString(PyExc_RuntimeError, "scipy.special inner loop called without its ufunc");
        return -1;
    }
    const auto *ufunc = reinterpret_cast<const PyUFuncObject *>(context->caller);
    for (int i = 0; i < ufunc->ntypes; ++i) {
        const char *types = ufunc->types + i * ufunc->nargs;
        bool match = true;
        for (int k = 0; k < ufunc->nargs && match; ++k) {
            match = types[k] == context->descriptors[k]->type_num;
        }
        if (!match) {
            continue;
        }
        std::unique_ptr<call_state> call;
        try {
            call = std::make_unique<call_state>();
        } catch (const std::bad_alloc &) {
            PyErr_NoMemory();
            return -1;
        }
        call->base.free = free_call_state;
        call->base.clone = clone_call_state;
        call->loop = ufunc->functions[i];
        call->data = ufunc->data[i];
        *out_loop = strided_loop;
        *out_aux = &call.release()->base;
        *flags = static_cast<NPY_ARRAYMETHOD_FLAGS>(0);
        return 0;
    }
    PyErr_Format(PyExc_RuntimeError, "scipy.special/%s: no inner loop for the resolved types", ufunc->name);
    return -1;
}

/** Clear the floating point exception flags NumPy checks, if any is set. */
inline void clear_fpe() {
    constexpr int flags = FE_DIVBYZERO | FE_OVERFLOW | FE_UNDERFLOW | FE_INVALID;
    if (std::fetestexcept(flags) != 0) {
        std::feclearexcept(flags);
    }
}

/** Redirects this thread's sf_error calls into a bit set while the scope lasts. */
class sink_scope {
    unsigned int *outer_;

  public:
    explicit sink_scope(unsigned int *sink) : outer_(sf_error_set_sink(sink)) {}
    ~sink_scope() { sf_error_set_sink(outer_); }
    sink_scope(const sink_scope &) = delete;
    sink_scope &operator=(const sink_scope &) = delete;
};

/**
 * @brief Report one error kind through sf_error.
 *
 * @param name Function name used in the message.
 * @param code Error kind.
 * @param in Inputs of an element that hit the error.
 * @param value Value returned for that element.
 * @return true if a Python exception is set on return.
 */
template <class T, class... Args>
bool report(const char *name, sf_error_t code, const std::tuple<Args...> &in, T value) {
    if (sf_error_get_action(code) == SF_ERROR_IGNORE) {
        return false;
    }
    char inputs[input_chars * sizeof...(Args) + 1];
    char result[input_chars];
    format_inputs(inputs, sizeof(inputs), in);
    format_shortest(result, sizeof(result), value);
    sf_error(name, code, "e.g. at input (%s), returned %s", inputs, result);

    PyGILState_STATE state = PyGILState_Ensure();
    const bool failed = PyErr_Occurred() != nullptr;
    PyGILState_Release(state);
    return failed;
}

} // namespace sf_result_detail

namespace xsf::numpy {

/**
 * @brief Inner loop for scalar functions returning sf_result<T>.
 *
 * An element's errors are the status it returns and every code it passed to
 * sf_error. Floating point exception flags are cleared, not reported,
 * when the loop ends. Each error kind is reported once per ufunc call, with
 * the inputs and value of the first element in iteration order that hit it;
 * when called outside a ufunc created by sf_ufunc, once per inner-loop call.
 */
template <typename Func, typename T, typename... Args, size_t... I>
struct ufunc_traits<Func, sf_result<T>(Args...), std::index_sequence<I...>> {
    static_assert((std::is_arithmetic_v<Args> && ...), "sf_result loops take scalar inputs only");

    static constexpr char types[sizeof...(Args) + 1] = {npy_typenum_v<Args>..., npy_typenum_v<T>};

    static void loop(char **args, const npy_intp *dims, const npy_intp *steps, void *data) {
        constexpr size_t nin = sizeof...(Args);
        const auto *ud = static_cast<ufunc_data<Func> *>(data);
        sf_result_detail::call_state *call = sf_result_detail::current_call;

        std::tuple<Args...> first[SF_ERROR__LAST];
        T first_value[SF_ERROR__LAST];
        bool seen[SF_ERROR__LAST] = {};
        {
            unsigned int codes;
            sf_result_detail::sink_scope sink(&codes);
            for (npy_intp i = 0; i < dims[0]; ++i) {
                const std::tuple<Args...> in{*reinterpret_cast<const Args *>(args[I] + i * steps[I])...};
                codes = 0;
                const sf_result<T> r = std::apply(ud->func, in);
                *reinterpret_cast<T *>(args[nin] + i * steps[nin]) = r.value;
                codes |= (1u << r.status) & ~1u;
                for (int c = SF_ERROR_OK + 1; codes != 0 && c < SF_ERROR__LAST; ++c) {
                    if ((codes >> c & 1u) && !seen[c]) {
                        seen[c] = true;
                        first[c] = in;
                        first_value[c] = r.value;
                    }
                }
            }
        }

        for (int c = SF_ERROR_OK + 1; c < SF_ERROR__LAST; ++c) {
            if (!seen[c] || (call != nullptr && call->reported[c])) {
                continue;
            }
            const sf_error_t code = static_cast<sf_error_t>(c);
            const bool failed = sf_result_detail::report(ud->name, code, first[code], first_value[code]);
            if (call != nullptr) {
                call->reported[code] = true;
                call->failed = call->failed || failed;
            }
        }
        sf_result_detail::clear_fpe();
    }
};

} // namespace xsf::numpy

/**
 * @brief Create a ufunc whose inner loops share error state across one call.
 *
 * Same as xsf::numpy::ufunc, except that every overload is registered as an
 * ArrayMethod: sf_result loops then report each error kind once per ufunc call
 * and end the call when a report sets a Python exception. NumPy still resolves
 * types through the legacy type table, which is identical to xsf::numpy::ufunc's.
 *
 * @param overloads Kernels of the ufunc; kept alive for the life of the process.
 * @param name Name of the ufunc.
 * @param doc Docstring of the ufunc.
 * @return New reference to the ufunc, or nullptr with a Python exception set.
 */
inline PyObject *sf_ufunc(xsf::numpy::ufunc_overloads overloads, const char *name, const char *doc) {
    static std::vector<xsf::numpy::ufunc_overloads> kept;

    if (PyErr_Occurred()) {
        return nullptr;
    }
    const int nout = overloads.has_return();
    const int nargs = overloads.nin_and_nout();
    const int ntypes = overloads.ntypes();
    xsf::numpy::ufunc_overloads &ov = kept.emplace_back(std::move(overloads));
    ov.set_name(name);
    ov.set_map_dims([](const npy_intp *, npy_intp *) {});

    // NumPy registers a legacy loop for every entry of the type table passed at
    // creation, and refuses a second loop for the same types. Create the ufunc
    // with an empty table, fill the table in, then register the ArrayMethods.
    PyObject *ufunc =
        PyUFunc_FromFuncAndData(nullptr, nullptr, nullptr, 0, nargs - nout, nout, PyUFunc_None, name, doc, 0);
    if (ufunc == nullptr) {
        return nullptr;
    }
    auto *uf = reinterpret_cast<PyUFuncObject *>(ufunc);
    uf->functions = ov.func();
    uf->data = ov.data();
    uf->types = ov.types();
    uf->ntypes = ntypes;

    PyType_Slot slots[] = {{NPY_METH_get_loop, reinterpret_cast<void *>(sf_result_detail::get_loop)}, {0, nullptr}};
    std::vector<PyArray_Descr *> descrs(nargs);
    std::vector<PyArray_DTypeMeta *> dtypes(nargs);
    for (int i = 0; i < ntypes; ++i) {
        for (int k = 0; k < nargs; ++k) {
            descrs[k] = PyArray_DescrFromType(ov.types()[i * nargs + k]);
            dtypes[k] = NPY_DTYPE(descrs[k]);
        }
        PyArrayMethod_Spec spec = {
            name, nargs - nout, nout, NPY_NO_CASTING, static_cast<NPY_ARRAYMETHOD_FLAGS>(0), dtypes.data(), slots
        };
        const int res = PyUFunc_AddLoopFromSpec(ufunc, &spec);
        for (int k = 0; k < nargs; ++k) {
            Py_DECREF(descrs[k]);
        }
        if (res < 0) {
            Py_DECREF(ufunc);
            return nullptr;
        }
    }
    return ufunc;
}
