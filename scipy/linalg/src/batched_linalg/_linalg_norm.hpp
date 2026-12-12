/*
 * Templated loops for `vector_norm` and `matrix_norm`
 */
#pragma once

namespace sp_linalg {


// Which matrix norm to compute; python side maps to these values
enum class Matrix_norm_ord : Py_ssize_t {
    m_fro       = 0,
    m_nuc       = 1,
    m_one       = 10,
    m_neg_one   = 11,
    m_two       = 20,
    m_neg_two   = 21,
    m_inf       = 30,
    m_neg_inf   = 31,
};


/*
 * @brief compute the +- 1 norm of a vector `data`
 *
 * @param data  The array containing the data.
 * @param n     The number of elements in the vector.
 * @param incx  The increment between subsequent elements in bytes.
 * @param neg   Whether to compute the + or - 1 norm.
 */
template <typename T, bool neg> inline real_of_t<T> _vector_norm_1(const T *data, const npy_intp n, const npy_intp incx) {
    const char *base = reinterpret_cast<const char *>(data);
    auto at = [&](const npy_intp i, real_of_t<T> *res) {
        const T data_ij = *reinterpret_cast<const T *>(base + i * incx);

        if constexpr (neg) {
            *res += 1 / std::abs(data_ij);
        } else {
            *res += std::abs(data_ij);
        }
    };

    // Main loop, separate accumulators for efficiency
    real_of_t<T> r0 = 0.0, r1 = 0.0, r2 = 0.0, r3 = 0.0;
    npy_intp i = 0;
    for (; i + 4 < n; i += 4) {
        at(i, &r0);
        at(i + 1, &r1);
        at(i + 2, &r2);
        at(i + 3, &r3);
    }

    for (; i < n; i++) { at(i, &r0); }

    // Collect results and return
    real_of_t<T> res = (r0 + r1) + (r2 + r3);
    if constexpr (neg) {
        return 1 / res;
    } else {
        return res;
    }
}


/*
 * @brief compute the +- 2 norm of a vector `data`.
 *
 * @param data  The array containing the data.
 * @param n     The number of elements in the vector.
 * @param incx  The increment between subsequent elements in bytes.
 * @param neg   Whether to compute the + or - 2 norm.
 */
template <typename T, bool neg> inline real_of_t<T> _vector_norm_2(const T *data, const npy_intp n, const npy_intp incx) {
    const char *base = reinterpret_cast<const char *>(data);
    auto at = [&] (const npy_intp i, real_of_t<T> *res) {
        const T data_ij = *reinterpret_cast<const T *>(base + i * incx);
        real_of_t<T> data_ij_squared;

        if constexpr (is_complex_v<T>) {
            data_ij_squared = std::real(data_ij) * std::real(data_ij) + std::imag(data_ij) * std::imag(data_ij);
        } else {
            data_ij_squared = data_ij * data_ij;
        }

        if constexpr (neg) {
            *res += 1 / data_ij_squared;
        } else {
            *res += data_ij_squared;
        }
    };

    // Main loop, separate accumulators for efficiency
    real_of_t<T> r0 = 0.0, r1 = 0.0, r2 = 0.0, r3 = 0.0;
    npy_intp i = 0;
    for (; i + 4 < n; i += 4) {
        at(i, &r0);
        at(i + 1, &r1);
        at(i + 2, &r2);
        at(i + 3, &r3);
    }

    for (; i < n; i++) {
        at(i, &r0);
    }

    // Collect results and return
    real_of_t<T> res = (r0 + r1) + (r2 + r3);
    if constexpr (neg) {
        return 1 / std::sqrt(res);
    } else {
        return std::sqrt(res);
    }
}

/*
 * @brief compute the +-infinity norm of a vector
 *
 * @param data  Pointer to the data.
 * @param n     The number of elements in the vector.
 * @param incx  The increment between subsequent elements in the vector, in bytes.
 * @param neg   Whether to compute the + or - infinity norm.
 */
template <typename T, bool neg> inline real_of_t<T> _vector_norm_inf(const T *data, const npy_intp n, const npy_intp incx) {
    const char *base = reinterpret_cast<const char *>(data);
    auto at = [&](const npy_intp i, real_of_t<T> *res) {
        const real_of_t<T> abs_data_ij = std::abs(*reinterpret_cast<const T *>(base + i * incx));

        if constexpr (neg) {
            if (abs_data_ij < *res) {
                *res = abs_data_ij;
            }
        } else {
            if (abs_data_ij > *res) {
                *res = abs_data_ij;
            }
        }
    };

    real_of_t<T> r0;
    if constexpr (neg) {
        r0 = std::numeric_limits<real_of_t<T>>::infinity();
    } else {
        r0 = 0.0;
    }
    real_of_t<T> r1 = r0, r2 = r0, r3 = r0;

    // Main loop, separate accumulators for efficiency
    npy_intp i = 0;
    for (; i + 4 < n; i += 4) {
        at(i, &r0);
        at(i + 1, &r1);
        at(i + 2, &r2);
        at(i + 3, &r3);
    }

    for (; i < n; i++) {
        at(i, &r0);
    }

    if constexpr (neg) {
        return std::min(std::min(r0, r1), std::min(r2, r3));
    } else {
        return std::max(std::max(r0, r1), std::max(r2, r3));
    }
}


/*
 * @brief compute the general p norm of vector
 *
 * @param data  Pointer to the data.
 * @param p     The exponent used in the computation of the p norm.
 * @param n     The number of elements in the vector.
 * @param incx  The increment between subsequent elements in the vector, in bytes.
 */
template <typename T> inline real_of_t<T> _vector_norm_general(const T *data, const f64 p, const npy_intp n, const npy_intp incx) {
    const char *base = reinterpret_cast<const char *>(data);
    auto at = [&](const npy_intp i, real_of_t<T> *res) {
        const T data_ij = *reinterpret_cast<const T *>(base + i * incx);
        *res += std::pow(std::abs(data_ij), p);
    };

    // Main loop, separate accumulators for efficiency
    real_of_t<T> r0 = 0.0, r1 = 0.0, r2 = 0.0, r3 = 0.0;
    npy_intp i = 0;
    for (; i + 4 < n; i += 4) {
        at(i, &r0);
        at(i + 1, &r1);
        at(i + 2, &r2);
        at(i + 3, &r3);
    }

    for (; i < n; i++) {
        at(i, &r0);
    }

    // Collect results and return
    real_of_t<T> res = (r0 + r1) + (r2 + r3);
    return std::pow(res, 1 / p);
}


/*
 * @brief compute the Frobenius norm of a matrix.
 *
 * @param data  Pointer to the data.
 * @param m     The number of rows in the matrix.
 * @param n     The number of columns in the matrix.
 * @param s0    The strides along the row dimension, in bytes.
 * @param s1    The strides along the column dimension, in bytes.
 * @param neg   Whether to compute the positive or negative norm.
 */
template <typename T, bool neg> inline real_of_t<T> _matrix_norm_F(const T *data, npy_intp m, npy_intp n, npy_intp s0, npy_intp s1) {
    // Swap axes if necessary to iterate over smallest stride
    if (std::abs(s1) < std::abs(s0)) {
        std::swap(s0, s1);
        std::swap(m, n);
    }

    const char *base = reinterpret_cast<const char *>(data);
    auto at = [&](const char *origin, const npy_intp j, real_of_t<T> *res) {
        const T data_ij = *reinterpret_cast<const T *>(origin + j * s0);

        real_of_t<T> data_ij_squared;
        if constexpr (is_complex_v<T>) {
            data_ij_squared = std::real(data_ij) * std::real(data_ij) + std::imag(data_ij) * std::imag(data_ij);
        } else {
            data_ij_squared = data_ij * data_ij;
        }

        if constexpr (neg) {
            *res += 1 / data_ij_squared;
        } else {
            *res += data_ij_squared;
        }
    };

    // Multiple accumulators for efficiency
    real_of_t<T> r0 = 0, r1 = 0, r2 = 0, r3 = 0;
    for (npy_intp i = 0; i < n; i++) {
        npy_intp j = 0;
        const char *column = base + i * s1;

        for (; j + 4 < m; j += 4) {
            at(column, j, &r0);
            at(column, j + 1, &r1);
            at(column, j + 2, &r2);
            at(column, j + 3, &r3);
        }

        for (; j < m; j++) {
            at(column, j, &r0);
        }
    }

    // Collect results and return
    real_of_t<T> res = (r0 + r1) + (r2 + r3);
    if constexpr (neg) {
        return std::sqrt(1 / res);
    } else {
        return std::sqrt(res);
    }
}


/**
 * @brief compute the +-1 norm of a matrix. This can also be used for the infinity norm by swapping row and column dimensions and strides.
 *
 * @param data  Pointer to the data.
 * @param m     The number of rows in the matrix.
 * @param n     The number of columns.
 * @param s0    Strides along the row dimension in bytes.
 * @param s1    Strides along the column dimension in bytes.
 * @param rwork Buffer of size `n` to use for storing intermediates in blocked implementation, put to zero internally.
 * @param neg   Whether the compute the +1 or -1 norm.
 */
template <typename T, bool neg> inline real_of_t<T> _matrix_norm_1(const T *data, const npy_intp m, const npy_intp n, const npy_intp s0, const npy_intp s1, real_of_t<T> *rwork) {
    const char *base = reinterpret_cast<const char *>(data);

    // Setup
    const npy_intp block_size = 8;
    const npy_intp m_blocks = m & ~(block_size - 1);
    const npy_intp n_blocks = n & ~(block_size - 1);

    memset(rwork, 0, n * sizeof(real_of_t<T>));

    // Main block
    for (npy_intp rb = 0; rb < m_blocks; rb += block_size) {
        for (npy_intp cb = 0; cb < n_blocks; cb += block_size) {
            const char *src_origin = base + rb * s0 + cb * s1;
            real_of_t<T> *rwork_origin = rwork + cb;

            for (npy_intp i = 0; i < block_size; i++) { // Iterate over different columns
                real_of_t<T> tmp = 0.0;

                for (npy_intp j = 0; j < block_size; j++) { // Iterate along a column
                    tmp += std::abs(*reinterpret_cast<const T *>(src_origin + j * s0 + i * s1));
                }

                rwork_origin[i] += tmp;
            }
        }
    }

    // Remaining rows
    if (m_blocks < m) {
        const npy_intp m_remain = m - m_blocks;

        for (npy_intp cb = 0; cb < n_blocks; cb += block_size) {
            const char *src_origin = base + m_blocks * s0 + cb * s1;
            real_of_t<T> *rwork_origin = rwork + cb;

            for (npy_intp i = 0; i < block_size; i++) {
                real_of_t<T> tmp = 0.0;

                for (npy_intp j = 0; j < m_remain; j++) {
                    tmp += std::abs(*reinterpret_cast<const T *>(src_origin + j * s0 + i * s1));
                }

                rwork_origin[i] += tmp;
            }
        }
    }

    // Remaining columns
    if (n_blocks < n) {
        const npy_intp n_remain = n - n_blocks;
        const char *src_origin = base + n_blocks * s1;
        real_of_t<T> *rwork_origin = rwork + n_blocks;

        for (npy_intp i = 0; i < n_remain; i++) {
            real_of_t<T> tmp = 0.0;

            for (npy_intp j = 0; j < m; j++) {
                tmp += std::abs(*reinterpret_cast<const T *>(src_origin + j * s0 + i * s1));
            }

            rwork_origin[i] += tmp;
        }
    }

    // Determine result
    real_of_t<T> res;
    if constexpr (neg) {
        res = std::numeric_limits<real_of_t<T>>::infinity();
    } else {
        res = 0.0;
    }

    for (npy_intp i = 0; i < n; i++) {
        if constexpr (neg) {
            if (rwork[i] < res) { res = rwork[i]; }
        } else {
            if (rwork[i] > res) { res = rwork[i]; }
        }
    }

    return res;
}


template <typename T> BatchStatus _vector_norm(PyArrayObject *ap_av, PyArrayObject *ap_res, f64 ord) {
    // -------------------------------------------------------------------
    // Input array attributes
    // -------------------------------------------------------------------
    char *A_data = PyArray_BYTES(ap_av);
    int ndim = PyArray_NDIM(ap_av);
    npy_intp *strides = PyArray_STRIDES(ap_av);
    npy_intp *shape = PyArray_DIMS(ap_av);

    real_of_t<T> *res_data = reinterpret_cast<real_of_t<T> *>(PyArray_DATA(ap_res));

    npy_intp outer_size = 1;
    for (int i = 0; i < ndim - 1; i++) { outer_size *= shape[i]; }

    // Data is bound to existing array and addressing happens using `npy_intp`,
    // hence no need for `checked_narrow`.

    // -------------------------------------------------------------------
    // Batching loop
    // -------------------------------------------------------------------
    T *slice_ptr_a = NULL;
    npy_intp intn = shape[ndim-1];
    npy_intp incx = strides[ndim-1];

    for (npy_intp idx = 0; idx < outer_size; idx++) {
        // The slices are vectors and `compute_slice_ptr` assumes matrices
        slice_ptr_a = compute_slice_ptr<T>(idx, A_data, ndim + 1, shape, strides);

        // XXX: introduce enum for fast paths & have general case as fallback?
        if (ord == 1) {
            res_data[idx] = _vector_norm_1<T, false>(slice_ptr_a, intn, incx);
        } else if (ord == -1) {
            res_data[idx] = _vector_norm_1<T, true>(slice_ptr_a, intn, incx);
        } else if (ord == 2) {
            res_data[idx] = _vector_norm_2<T, false>(slice_ptr_a, intn, incx);
        } else if (ord == -2) {
            res_data[idx] = _vector_norm_2<T, true>(slice_ptr_a, intn, incx);
        } else if (ord == std::numeric_limits<f64>::infinity()) {
            res_data[idx] = _vector_norm_inf<T, false>(slice_ptr_a, intn, incx);
        } else if (ord == -std::numeric_limits<f64>::infinity()) {
            res_data[idx] = _vector_norm_inf<T, true>(slice_ptr_a, intn, incx);
        } else {
            res_data[idx] = _vector_norm_general<T>(slice_ptr_a, ord, intn, incx);
        }
    }

    return {};
}


template <typename T> BatchStatus _matrix_norm(PyArrayObject *ap_Am, PyArrayObject *ap_res, Matrix_norm_ord ord, SliceStatusVec& vec_status) {
    // -------------------------------------------------------------------
    // Input array attributes
    // -------------------------------------------------------------------
    char *A_data = PyArray_BYTES(ap_Am);
    int ndim = PyArray_NDIM(ap_Am);
    npy_intp *strides = PyArray_STRIDES(ap_Am);
    npy_intp *shape = PyArray_SHAPE(ap_Am);

    real_of_t<T> *res_data = reinterpret_cast<real_of_t<T> *>(PyArray_DATA(ap_res));

    npy_intp outer_size = 1;
    for (int i = 0; i < ndim - 2; i++) { outer_size *= shape[i]; }

    bool needs_svd = (ord == Matrix_norm_ord::m_nuc || ord == Matrix_norm_ord::m_two || ord == Matrix_norm_ord::m_neg_two);

    // -------------------------------------------------------------------
    // Workspace allocation (when norms require SVD)
    // -------------------------------------------------------------------

    char jobu = 'N', jobvt = 'N';
    char range = (ord == Matrix_norm_ord::m_nuc) ? 'A' : 'I';

    npy_intp m = shape[ndim - 2], n = shape[ndim - 1];
    CBLAS_INT intm, intn;
    if (!checked_narrow<CBLAS_INT>(m, &intm) || !checked_narrow<CBLAS_INT>(n, &intn)) {
        return {BatchCode::too_large, nullptr, std::max(m, n)};
    }

    CBLAS_INT min_mn = std::min(m, n);
    CBLAS_INT il = (ord == Matrix_norm_ord::m_two) ? 1 : min_mn;
    CBLAS_INT iu = il;
    real_of_t<T> vl = 0, vu = 0;
    CBLAS_INT ns = 0;
    T tmp = 0;
    CBLAS_INT info = 0;

    std::uint64_t rwork_size = 0;
    CBLAS_INT lwork = 0;
    if (needs_svd) {
        if constexpr (is_complex_v<T>) {
            rwork_size = 17 * min_mn * min_mn;
        } else {
            rwork_size = 0;
        }
    } else {
        if (ord == Matrix_norm_ord::m_one || ord == Matrix_norm_ord::m_neg_one) {
            rwork_size = n;
        } else if (ord == Matrix_norm_ord::m_inf || ord == Matrix_norm_ord::m_neg_inf) {
            rwork_size = m;
        } else {
            rwork_size = 0;
        }
    }

    Workspace<real_of_t<T>> rwork;
    rwork = alloc_workspace<real_of_t<T>>(rwork_size);

    Workspace<CBLAS_INT> iwork;
    if (needs_svd) {
        iwork = alloc_workspace<CBLAS_INT>(12 * min_mn);

        if constexpr (!is_complex_v<T>) {
            lapack::gesvdx(jobu, jobvt, range, intm, intn, NULL, intm, vl, vu, il, iu, &ns, NULL, NULL, intm, NULL, intn, &tmp, -1, iwork.get(), &info);
        } else {
            lapack::gesvdx(jobu, jobvt, range, intm, intn, NULL, intm, vl, vu, il, iu, &ns, NULL, NULL, intm, NULL, intn, &tmp, -1, rwork.get(), iwork.get(), &info);
        }

        if (info != 0) { return {BatchCode::lapack_error, "gesvdx", info}; }

        int64_t size = 0;
        lwork = _calc_lwork(tmp, 1.0, &size);
        if (lwork < 0) { return {BatchCode::too_large, "gesvdx", size}; }
    }

    /*
     * Allocate memory and chop buffer into parts
     *
     *   lwork   mn
     * |-------|----|
     * ^       ^
     * work    data_A
     */
    const std::uint64_t mn = (std::uint64_t)m * n;
    auto buf = alloc_workspace<T>(lwork + mn);
    auto S = alloc_workspace<real_of_t<T>>(min_mn + 1); // XXX: temporary shim, see gh-26824

    // Partition buffer
    T *cursor = buf.get();
    T *work = cursor; cursor += lwork;
    T *data_A = cursor;
    real_of_t<T> *data_S = S.get();


    // -------------------------------------------------------------------
    // Main batching loop
    // -------------------------------------------------------------------
    T *slice_ptr_A = NULL;
    SliceStatus slice_status;
    real_of_t<T> res = 0;
    real_of_t<T> *res_ptr = res_data;

    npy_intp s0 = strides[ndim - 2];
    npy_intp s1 = strides[ndim - 1];

    for (npy_intp idx = 0; idx < outer_size; idx++) {
        init_status(slice_status, idx, St::GENERAL);
        slice_ptr_A = compute_slice_ptr<T>(idx, A_data, ndim, shape, strides);

        switch (ord) {
            case Matrix_norm_ord::m_fro:
                res_ptr[idx] = _matrix_norm_F<T, false>(slice_ptr_A, intm, intn, s0, s1);
                break;

            case Matrix_norm_ord::m_nuc:
                copy_strided_to_f(data_A, slice_ptr_A, m, n, s0, s1, m);
                if constexpr (!is_complex_v<T>) {
                    lapack::gesvdx(jobu, jobvt, range, intm, intn, data_A, intm, vl, vu, il, iu, &ns, data_S, NULL, intm, NULL, intn, work, lwork, iwork.get(), &info);
                } else {
                    lapack::gesvdx(jobu, jobvt, range, intm, intn, data_A, intm, vl, vu, il, iu, &ns, data_S, NULL, intm, NULL, intn, work, lwork, rwork.get(), iwork.get(), &info);
                }
                res = 0;
                for (npy_intp i = 0; i < min_mn; i++) { res += data_S[i]; }
                res_ptr[idx] = res;
                break;

            case Matrix_norm_ord::m_one:
                res_ptr[idx] = _matrix_norm_1<T, false>(slice_ptr_A, intm, intn, s0, s1, rwork.get());
                break;

            case Matrix_norm_ord::m_neg_one:
                res_ptr[idx] = _matrix_norm_1<T, true>(slice_ptr_A, intm, intn, s0, s1, rwork.get());
                break;

            case Matrix_norm_ord::m_two:
                copy_strided_to_f(data_A, slice_ptr_A, m, n, s0, s1, m);
                if constexpr (!is_complex_v<T>) {
                    lapack::gesvdx(jobu, jobvt, range, intm, intn, data_A, intm, vl, vu, il, iu, &ns, data_S, NULL, intm, NULL, intn, work, lwork, iwork.get(), &info);
                } else {
                    lapack::gesvdx(jobu, jobvt, range, intm, intn, data_A, intm, vl, vu, il, iu, &ns, data_S, NULL, intm, NULL, intn, work, lwork, rwork.get(), iwork.get(), &info);
                }
                res_ptr[idx] = data_S[0];
                break;

            case Matrix_norm_ord::m_neg_two:
                copy_strided_to_f(data_A, slice_ptr_A, m, n, s0, s1, m);
                if constexpr (!is_complex_v<T>) {
                    lapack::gesvdx(jobu, jobvt, range, intm, intn, data_A, intm, vl, vu, il, iu, &ns, data_S, NULL, intm, NULL, intn, work, lwork, iwork.get(), &info);
                } else {
                    lapack::gesvdx(jobu, jobvt, range, intm, intn, data_A, intm, vl, vu, il, iu, &ns, data_S, NULL, intm, NULL, intn, work, lwork, rwork.get(), iwork.get(), &info);
                }
                res_ptr[idx] = data_S[0];
                break;

            case Matrix_norm_ord::m_inf:
                // Effectively transpose to iterate over rows instead of columns
                res_ptr[idx] = _matrix_norm_1<T, false>(slice_ptr_A, intn, intm, s1, s0, rwork.get());
                break;

            case Matrix_norm_ord::m_neg_inf:
                res_ptr[idx] = _matrix_norm_1<T, true>(slice_ptr_A, intn, intm, s1, s0, rwork.get());
                break;
        }

        if (info != 0) {
            slice_status.lapack_info = info;
            vec_status.push_back(slice_status);

            return {};
        }
    }

    return {};
}



} // namespace sp_linalg
