#pragma once

#include "sf_error.h"

/**
 * @brief Value of one scalar special-function evaluation and the error it hit.
 *
 * @tparam T Floating point type of the value.
 */
template <class T>
struct sf_result {
    T value;            /**< Computed value. */
    sf_error_t status;  /**< SF_ERROR_OK, or the error the value is subject to. */
};

/**
 * @brief Report the status of a single evaluation and return its value.
 *
 * Used by scalar callers, which have no ufunc loop to report on their behalf.
 *
 * @param name Function name used in the message.
 * @param r Result of the evaluation.
 * @return r.value
 */
template <class T>
T sf_result_value(const char *name, sf_result<T> r) {
    if (r.status != SF_ERROR_OK) {
        sf_error(name, r.status, nullptr);
    }
    return r.value;
}
