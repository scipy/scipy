#ifndef __DIA_H__
#define __DIA_H__

#include <algorithm>
#include <vector>

using std::min, std::max;

template <class I, class T>
T min_el(const T vec[], I len) {
  return *std::min_element(vec, vec + len);
}

template <class I, class T>
T max_el(const T vec[], I len) {
  return *std::max_element(vec, vec + len);
}


/*
 * Compute DIA matrix output = A * B for DIA matrices A, B
 *
 *
 * Input Arguments:
 *   npy_int64  A_rows        - number of rows in A
 *   npy_int64  A_cols        - number of columns in A
 *   npy_int64  A_diags       - number of diagonals in A
 *   npy_int64  A_L           - length of each diagonal in A
 *   I  A_offsets[A_diags]    - diagonal offsets in A
 *   T  A_data[A_diags,A_L]   - diagonals data of A
 *   npy_int64  B_cols        - number of columns in B
 *   npy_int64  B_diags       - number of diagonals in B
 *   npy_int64  B_L           - length of each diagonal in B
 *   I  B_offsets[B_diags]    - diagonal offsets in B
 *   T  B_data[B_diags,B_L]   - diagonals data of B
 *
 * Output Arguments:
 *   V  offsets               - diagonal offsets
 *   W  data                  - diagonals data
 *
 * Note:
 *   Number of diagonals in output (diags) is the length of output offsets;
 *   length of each diagonal (L) equals B_L; data dimensions are [diags,L]
 *   Negative offsets correspond to lower diagonals
 *   Positive offsets correspond to upper diagonals
 *
 */
template <class I, class T>
void dia_matmat(const npy_int64 A_rows,
                const npy_int64 A_cols,
                const npy_int64 A_diags,
                const npy_int64 A_L,
                const I A_offsets[],
                const T A_data[],
                const npy_int64 B_cols,
                const npy_int64 B_diags,
                const npy_int64 B_L,
                const I B_offsets[],
                const T B_data[],
                std::vector<I>* offsets,
                std::vector<T>* data)
{
    const npy_int64 B_rows = A_cols,
                    rows = A_rows, cols = B_cols,
                    L = min(cols, B_L);

    if (A_diags == 0 || B_diags == 0 || rows == 0 || cols == 0 || L == 0) {
        return;
    }

    // range of combinations of input offsets
    const npy_int64 min_map_ofs = npy_int64(min_el(A_offsets, A_diags)) + min_el(B_offsets, B_diags),
                    max_map_ofs = npy_int64(max_el(A_offsets, A_diags)) + max_el(B_offsets, B_diags);
    // limits for output offsets
    const npy_int64 min_ofs = max(min_map_ofs, 1 - rows),
                    max_ofs = min(max_map_ofs, L - 1);
    if (min_ofs > max_ofs) {
        return;
    }
    // mark output offsets
    std::vector<npy_int64> buf(max_map_ofs - min_map_ofs + 1);
    // (alias to buf indexable from [min_map_ofs] to [max_map_ofs];
    //  only [min_ofs] to [max_ofs] will be used later)
    npy_int64* ofs_map = buf.data() - min_map_ofs;
    for (npy_int64 i = 0; i < A_diags; ++i)
        for (npy_int64 j = 0; j < B_diags; ++j)
            ofs_map[npy_int64(A_offsets[i]) + B_offsets[j]] = 1;
    // enumerate marks
    offsets->resize(max_ofs - min_ofs + 1);
    npy_int64 N_ofs = 0;
    for (npy_int64 ofs = min_ofs; ofs <= max_ofs; ++ofs)
        if (ofs_map[ofs]) {
            (*offsets)[N_ofs] = static_cast<I>(ofs);
            ofs_map[ofs] = N_ofs;
            ++N_ofs;
        }
    offsets->resize(N_ofs);

    // allocate output diagonals, filled with zeros
    data->resize((size_t)N_ofs * L);
    // loop over diagonals in B
    for (npy_int64 B_i = 0; B_i < B_diags; ++B_i) {
        const npy_int64 B_ofs = B_offsets[B_i];
        const T* B_diag_r = B_data + npy_intp(B_L) * B_i + B_ofs; // row-indexed
        // span of data within current (row-indexed) B diagonal
        const npy_int64 B_j_beg = max(-B_ofs, npy_int64(0)),
                        B_j_end = min(min(B_cols, B_L) - B_ofs, B_rows);
        // loop over diagonals in A
        for (npy_int64 A_i = 0; A_i < A_diags; ++A_i) {
            const npy_int64 A_ofs = A_offsets[A_i];
            const T* A_diag_c = A_data + npy_intp(A_L) * A_i; // column-indexed
            // output offset and corresponding diagonal
            const npy_int64 ofs = A_ofs + B_ofs;
            if (ofs < min_ofs or ofs > max_ofs)
                continue;
            T* diag_r = data->data() + npy_intp(L) * ofs_map[ofs] + B_ofs; // row-indexed
            // overlapping span of data within current B and A diagonals
            const npy_int64 j_beg = max(B_j_beg, A_ofs),
                            j_end = min({B_j_end, A_cols, A_L, A_rows + A_ofs});
            // add partial product to output
            for (npy_int64 j = j_beg; j < j_end; ++j)
                diag_r[j] += A_diag_c[j] * B_diag_r[j];
        }
    }
}


/*
 * Compute Y += A * X for DIA matrix A and dense vectors X, Y
 *
 *
 * Input Arguments:
 *   npy_int64  n_row    - number of rows in A
 *   npy_int64  n_col    - number of columns in A
 *   npy_int64  n_diags  - number of diagonals
 *   npy_int64  L        - length of each diagonal
 *   I  offsets[n_diags] - diagonal offsets
 *   T  diags[n_diags,L] - nonzeros
 *   T  Xx[n_col]        - input vector
 *
 * Output Arguments:
 *   T  Yx[n_row]        - output vector
 *
 * Note:
 *   Output array Yx must be preallocated
 *   Negative offsets correspond to lower diagonals
 *   Positive offsets correspond to upper diagonals
 *
 */
template <class I, class T>
void dia_matvec(const npy_int64 n_row,
                const npy_int64 n_col,
                const npy_int64 n_diags,
                const npy_int64 L,
                const I offsets[],
                const T diags[],
                const T Xx[],
                      T Yx[])
{
    for (npy_int64 i = 0; i < n_diags; i++){
        const npy_int64 k = offsets[i];  //diagonal offset

        const npy_int64 i_start = max<npy_int64>(0, -k);
        const npy_int64 j_start = max<npy_int64>(0, k);
        const npy_int64 j_end   = min<npy_int64>(min<npy_int64>(n_row + k, n_col), L);

        const npy_int64 N = j_end - j_start;  //number of elements to process

        const T * diag = diags + (npy_intp)i * L + j_start;
        const T * x = Xx + j_start;
              T * y = Yx + i_start;

        for (npy_int64 n = 0; n < N; n++) {
            y[n] += diag[n] * x[n];
        }
    }
}


/*
 * Compute output += A * B for DIA matrix A and dense matrices B, output
 *
 *
 * Input Arguments:
 *   npy_int64  A_rows        - number of rows in A
 *   npy_int64  A_cols        - number of columns in A
 *   npy_int64  A_diags       - number of diagonals in A
 *   npy_int64  A_L           - length of each diagonal in A
 *   I  offsets[A_diags]      - diagonal offsets in A
 *   T  A_data[A_diags,A_L]   - diagonals data of A
 *   npy_int64  B_cols        - number of columns in B
 *   T  B_data[A_rows,B_cols] - data of B (in C order)
 *
 * Output Arguments:
 *   T  data[A_rows,B_cols]   - output data (in C order)
 *
 * Note:
 *   Output array data must be preallocated
 *   Number of rows in B must be equal A_cols
 *   Negative offsets correspond to lower diagonals
 *   Positive offsets correspond to upper diagonals
 *
 */
template <class I, class T>
void dia_matvecs(const npy_int64 A_rows,
                 const npy_int64 A_cols,
                 const npy_int64 A_diags,
                 const npy_int64 A_L,
                 const I A_offsets[],
                 const T A_data[],
                 const npy_int64 B_cols,
                 const T B_data[],
                       T data[])
{
    const npy_int64 rows = A_rows, cols = B_cols,
                    k_end = min(A_cols, A_L); // for index along A columns and B rows
    // loop over output rows
    for (npy_int64 i = 0; i < rows; ++i) {
        T* row = data + npy_intp(cols) * i;
        // loop over diagonals in A
        for (npy_int64 n = 0; n < A_diags; ++n) {
            const npy_int64 k = i + A_offsets[n];
            if (k < 0 or k >= k_end)
                continue;
            // element at i-th row, k-th column in A
            const T a = A_data[npy_intp(A_L) * n + k];
            // k-th row in B
            const T* B_row = B_data + npy_intp(B_cols) * k;
            // loop over columns in current output row
            for (npy_int64 j = 0; j < cols; ++j)
                row[j] += a * B_row[j];
        }
    }
}


/*
 * Compute B = A for DIA matrix A, CSR matrix B
 *
 *
 * Input Arguments:
 *   npy_int64  n_rows   - number of rows in A
 *   npy_int64  n_cols   - number of columns in A
 *   npy_int64  n_diags  - number of diagonals in A
 *   npy_int64  L        - length of each diagonal in A
 *   I  offsets[n_diags] - diagonal offsets in A
 *   T  data[n_diags,L]  - diagonals data of A (in C order)
 *   I  order[n_diags]   - indices for traversing offsets[] in ascending order
 *
 * Output Arguments:
 *   T  csr_data[max_nnz] - CSR format data array for B
 *   I  indices[max_nnz]  - CSR format index array for B
 *   I  indptr[n_rows+1]  - CSR format index pointer array for B
 *
 * Return Value:
 *   I  nnz               - number of (non-zero) values stored in B
 *
 * Note:
 *   Output arrays csr_data, indices and indptr must be preallocated and have
 *   sufficient size (with max_nnz >= nnz == A.count_nonzero()), then resulting
 *   arrays csr_data and indices must be truncated to the actual size returned
 *   as nnz
 *
 * Note:
 *   Output has canonical CSR format (sorted indices and no duplicates)
 *
 */
template <class I, class T>
I dia_tocsr(const npy_int64 n_rows,
            const npy_int64 n_cols,
            const npy_int64 n_diags,
            const npy_int64 L,
            const I offsets[],
            const T data[],
            const I order[],
                  T csr_data[],
                  I indices[],
                  I indptr[])
{
    const npy_int64 j_end = min(L, n_cols); // columns limit
    indptr[0] = 0;
    I nnz = 0;
    // loop over rows
    for (npy_int64 i = 0; i < n_rows; ++i) {
        // loop over offsets in ascending order
        for (npy_int64 k = 0; k < n_diags; ++k) {
            const npy_int64 n = order[k], // index of diagonal
                            j = i + offsets[n]; // column
            if (j < 0 or j >= j_end)
                continue;
            const T x = data[npy_intp(L) * n + j];
            if (x != 0) {
                indices[nnz] = static_cast<I>(j);
                csr_data[nnz] = x;
                ++nnz;
            }
        }
        indptr[1 + i] = nnz;
    }
    return nnz; // actual output lengths
}


#endif
