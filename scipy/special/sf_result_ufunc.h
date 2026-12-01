#pragma once

#include <cstdio>
#include <cstdlib>
#include <limits>
#include <tuple>
#include <type_traits>

#include "sf_error.h"
#include "sf_result.h"
#include "xsf/numpy.h"

namespace sf_result_detail {

/** Characters reserved per input in an error message; holds any formatted value plus ", ". */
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
        int len = 0;
        for (int p = 1; p <= std::numeric_limits<V>::max_digits10; ++p) {
            len = std::snprintf(buf, size, "%.*g", p, static_cast<double>(v));
            if (static_cast<V>(std::strtod(buf, nullptr)) == v) {
                break;
            }
        }
        return len;
    } else {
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

} // namespace sf_result_detail

namespace xsf::numpy {

/**
 * @brief Inner loop for scalar functions returning sf_result<T>.
 *
 * Stores each value, keeps the inputs of the first element that hit each error
 * kind, and after the loop reports each kind once through sf_error, which
 * applies the actions set by scipy.special.errstate.
 */
template <typename Func, typename T, typename... Args, size_t... I>
struct ufunc_traits<Func, sf_result<T>(Args...), std::index_sequence<I...>> {
    static_assert((std::is_arithmetic_v<Args> && ...), "sf_result loops take scalar inputs only");

    static constexpr char types[sizeof...(Args) + 1] = {npy_typenum_v<Args>..., npy_typenum_v<T>};

    static void loop(char **args, const npy_intp *dims, const npy_intp *steps, void *data) {
        constexpr size_t nin = sizeof...(Args);
        const auto *ud = static_cast<ufunc_data<Func> *>(data);

        std::tuple<Args...> first[SF_ERROR__LAST];
        bool seen[SF_ERROR__LAST] = {};

        for (npy_intp i = 0; i < dims[0]; ++i) {
            const std::tuple<Args...> in{*reinterpret_cast<const Args *>(args[I] + i * steps[I])...};
            const sf_result<T> r = std::apply(ud->func, in);
            *reinterpret_cast<T *>(args[nin] + i * steps[nin]) = r.value;
            if (r.status != SF_ERROR_OK && !seen[r.status]) {
                seen[r.status] = true;
                first[r.status] = in;
            }
        }

        for (int code = SF_ERROR_OK + 1; code < SF_ERROR__LAST; ++code) {
            if (seen[code]) {
                char inputs[sf_result_detail::input_chars * nin + 1];
                sf_result_detail::format_inputs(inputs, sizeof(inputs), first[code]);
                sf_error(ud->name, static_cast<sf_error_t>(code), "first at input (%s)", inputs);
            }
        }
        set_error_check_fpe(ud->name);
    }
};

} // namespace xsf::numpy
