#ifndef __BSR_H__
#define __BSR_H__

#include "csr.h"

#include <vector>
#include <algorithm>
#include <functional>
#include <numeric>
#include <type_traits>

#include "dense.h"

static inline npy_int64 diagonal_size(const npy_int64 k,
                                      const npy_int64 rows,
                                      const npy_int64 cols)
{
    return std::min(rows + std::min(k, (npy_int64)0),
                    cols - std::max(k, (npy_int64)0));
}


template <class I, class T>
void bsr_diagonal(const npy_int64 k,
                  const npy_int64 n_brow,
                  const npy_int64 n_bcol,
                  const npy_int64 R,
                  const npy_int64 C,
                  const I Ap[],
                  const I Aj[],
                  const T Ax[],
                        T Yx[])
{
    const npy_intp RC = (npy_intp)R * C;
    const npy_int64 D = diagonal_size(k, n_brow * R, n_bcol * C);
    if (D <= 0) {
        return;
    }
    const npy_int64 first_row = (k >= 0) ? 0 : -k;
    /* First and next-to-last brows of the diagonal. */
    const npy_int64 first_brow = first_row / R;
    const npy_int64 last_brow = (first_row + D - 1) / R + 1;

    for (npy_int64 brow = first_brow; brow < last_brow; ++brow) {
        /* First and next-to-last bcols of the diagonal in this brow. */
        const npy_int64 first_bcol = (brow * R + k) / C;
        const npy_int64 last_bcol = ((brow + 1) * R + k - 1) / C + 1;

        for (npy_intp jj = Ap[brow]; jj < Ap[brow + 1]; ++jj) {
            const npy_int64 bcol = Aj[jj];

            if (first_bcol <= bcol && bcol < last_bcol) {
                /*
                 * Compute and extract diagonal of block corresponding to the
                 * k-th overall diagonal and add it to output in right place.
                 */
                const npy_int64 block_k = brow * R + k - bcol * C;
                const npy_int64 block_D = diagonal_size(block_k, R, C);
                const npy_int64 block_first_row = (block_k >= 0) ? 0 : -block_k;
                const npy_int64 Y_idx = brow * R + block_first_row - first_row;
                const npy_intp Ax_idx = RC * jj +
                                        ((block_k >= 0) ? (npy_intp)block_k :
                                                          -(npy_intp)C * block_k);

                for (npy_int64 kk = 0; kk < block_D; ++kk) {
                    Yx[Y_idx + kk] += Ax[Ax_idx + kk * (C + 1)];
                }

            }
        }
    }
}

/*
 * Scale the rows of a BSR matrix *in place*
 *
 *   A[i,:] *= X[i]
 *
 */
template <class I, class T>
void bsr_scale_rows(const npy_int64 n_brow,
                    const npy_int64 n_bcol,
                    const npy_int64 R,
                    const npy_int64 C,
                    const I Ap[],
                    const I Aj[],
                          T Ax[],
                    const T Xx[])
{
    (void)n_bcol;
    (void)Aj;
    const npy_intp RC = (npy_intp)R*C;

    for(npy_int64 i = 0; i < n_brow; i++){
        const T * row_scales = Xx + (npy_intp)R*i;

        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
           T * block = Ax + RC*jj;

            for(npy_int64 bi = 0; bi < R; bi++){
                scal(C, row_scales[bi], block + (npy_intp)C*bi);
            }
        }
    }
}

/*
 * Scale the columns of a BSR matrix *in place*
 *
 *   A[:,i] *= X[i]
 *
 */
template <class I, class T>
void bsr_scale_columns(const npy_int64 n_brow,
                       const npy_int64 n_bcol,
                       const npy_int64 R,
                       const npy_int64 C,
                       const I Ap[],
                       const I Aj[],
                             T Ax[],
                       const T Xx[])
{
    (void)n_bcol;
    const I bnnz = Ap[n_brow];
    const npy_intp RC  = (npy_intp)R*C;
    for(I i = 0; i < bnnz; i++){
        const T * scales = Xx + (npy_intp)C*Aj[i] ;
        T * block = Ax + RC*i;

        for(npy_int64 bi = 0; bi < R; bi++){
            for(npy_int64 bj = 0; bj < C; bj++){
                block[(npy_intp)C*bi + bj] *= scales[bj];
            }
        }

    }
}



/*
 * Sort the column block indices of a BSR matrix inplace
 *
 * Input Arguments:
 *   npy_int64 n_brow - number of row blocks in A
 *   npy_int64 n_bcol - number of column blocks in A
 *   npy_int64 R      - rows per block
 *   npy_int64 C      - columns per block
 *   I  Ap[n_brow+1]  - row pointer
 *   I  Aj[nblk(A)]   - column indices
 *   T  Ax[nnz(A)]    - nonzeros
 *
 */
template <class I, class T>
void bsr_sort_indices(const npy_int64 n_brow,
                      const npy_int64 n_bcol,
                      const npy_int64 R,
                      const npy_int64 C,
                            I Ap[],
                            I Aj[],
                            T Ax[])
{
    (void)n_bcol;
    if( R == 1 && C == 1 ){
        csr_sort_indices(n_brow, Ap, Aj, Ax);
        return;
    }


    const I nblks = Ap[n_brow];
    if (nblks <= 1) return;

    const npy_intp RC    = (npy_intp)R*C;
    const npy_intp nnz   = (npy_intp)RC*nblks;

    //compute permutation of blocks using CSR
    std::vector<I> perm(nblks);
    std::iota(perm.begin(), perm.end(), 0);
    csr_sort_indices(n_brow, Ap, Aj, perm.data());

    std::vector<T> Ax_copy(nnz);
    std::copy(Ax, Ax + nnz, Ax_copy.begin());

    for(I i = 0; i < nblks; i++){
        const T * input = &Ax_copy[RC * perm[i]];
              T * output = Ax + RC*i;
        std::copy(input, input + RC, output);
    }
}


/*
 * Compute transpose(A) BSR matrix A
 *
 * Input Arguments:
 *   npy_int64 n_brow - number of row blocks in A
 *   npy_int64 n_bcol - number of column blocks in A
 *   npy_int64 R      - rows per block
 *   npy_int64 C      - columns per block
 *   I  Ap[n_brow+1]  - row pointer
 *   I  Aj[nblk(A)]   - column indices
 *   T  Ax[nnz(A)]    - nonzeros
 *
 * Output Arguments:
 *   I  Bp[n_col+1]   - row pointer
 *   I  Bj[nblk(A)]   - column indices
 *   T  Bx[nnz(A)]    - nonzeros
 *
 * Note:
 *   Output arrays Bp, Bj, Bx must be preallocated
 *
 * Note:
 *   Input:  column indices *are not* assumed to be in sorted order
 *   Output: row indices *will be* in sorted order
 *
 *   Complexity: Linear.  Specifically O(nnz(A) + max(n_row,n_col))
 *
 */
template <class I, class T>
void bsr_transpose(const npy_int64 n_brow,
                   const npy_int64 n_bcol,
                   const npy_int64 R,
                   const npy_int64 C,
                   const I Ap[],
                   const I Aj[],
                   const T Ax[],
                         I Bp[],
                         I Bj[],
                         T Bx[])
{
    const I nblks = Ap[n_brow];
    const npy_intp RC    = (npy_intp)R*C;

    //compute permutation of blocks using transpose(CSR)
    std::vector<I> perm_in (nblks);
    std::vector<I> perm_out(nblks);
    std::iota(perm_in.begin(), perm_in.end(), 0);

    csr_tocsc(n_brow, n_bcol, Ap, Aj, perm_in.data(), Bp, Bj, perm_out.data());

    for(I i = 0; i < nblks; i++){
        const T * Ax_blk = Ax + RC * perm_out[i];
              T * Bx_blk = Bx + RC * i;
        for(npy_int64 r = 0; r < R; r++){
            for(npy_int64 c = 0; c < C; c++){
                Bx_blk[(npy_intp)c * R + r] = Ax_blk[(npy_intp)r * C + c];
            }
        }
    }
}



template <class I, class T>
void bsr_matmat(const npy_int64 maxnnz,
                const npy_int64 n_brow,  const npy_int64 n_bcol,
                const npy_int64 R,       const npy_int64 C,       const npy_int64 N,
                const I Ap[],    const I Aj[],    const T Ax[],
                const I Bp[],    const I Bj[],    const T Bx[],
                      I Cp[],          I Cj[],          T Cx[])
{
    assert(R > 0 && C > 0 && N > 0);

    if( R == 1 && N == 1 && C == 1 ){
        // Use CSR for 1x1 blocksize
        csr_matmat(n_brow, n_bcol, Ap, Aj, Ax, Bp, Bj, Bx, Cp, Cj, Cx);
        return;
    }

    if (n_brow == 0 || n_bcol == 0) {
        std::fill(Cp, Cp + n_brow + 1, 0);
        return;
    }

    const npy_intp RC = (npy_intp)R*C;
    const npy_intp RN = (npy_intp)R*N;
    const npy_intp NC = (npy_intp)N*C;

    std::fill( Cx, Cx + RC * maxnnz, 0 ); //clear output array

    std::vector<I>  next(n_bcol,-1);
    std::vector<T*> mats(n_bcol);

    npy_intp nnz = 0;
    Cp[0] = 0;

    for(npy_int64 i = 0; i < n_brow; i++){
        I head   = -2;
        I length =  0;

        I jj_start = Ap[i];
        I jj_end   = Ap[i+1];
        for(I jj = jj_start; jj < jj_end; jj++){
            I j = Aj[jj];

            I kk_start = Bp[j];
            I kk_end   = Bp[j+1];
            for(I kk = kk_start; kk < kk_end; kk++){
                I k = Bj[kk];

                if(next[k] == -1){
                    next[k] = head;
                    head = k;
                    Cj[nnz] = k;
                    mats[k] = Cx + RC*nnz;
                    nnz++;
                    length++;
                }

                const T * A = Ax + jj*RN;
                const T * B = Bx + kk*NC;

                gemm(R, C, N, A, B, mats[k]);
            }
        }

        for(I jj = 0; jj < length; jj++){
            I temp = head;
            head = next[head];
            next[temp] = -1; //clear arrays
        }

        Cp[i+1] = static_cast<I>(nnz);
    }
}


template <class I, class T>
bool is_nonzero_block(const T block[], const I blocksize){
    for(I i = 0; i < blocksize; i++){
        if(block[i] != 0){
            return true;
        }
    }
    return false;
}


template <class I, class T, class T2, class bin_op>
I bsr_binop_scan_columns(I head, const I length, I nnz, const npy_intp RC,
                         I* next, T* A_row, T* B_row, I* Cj, T2* Cx)
{
    const bin_op op{};
    for(I jj = 0; jj < length; jj++){
        // compute binary_op(block_A, block_B)
        for(npy_intp n = 0; n < RC; n++)
            Cx[RC * nnz + n] = op(A_row[RC*head + n], B_row[RC*head + n]);

        // advance counter if block is nonzero
        if( is_nonzero_block(Cx + (RC * nnz), RC) )
            Cj[nnz++] = head;

        // clear block_A and block_B values
        for(npy_intp n = 0; n < RC; n++){
            A_row[RC*head + n] = 0;
            B_row[RC*head + n] = 0;
        }

        I temp = head;
        head = next[head];
        next[temp] = -1;
    }
    return nnz;
}


/*
 * Compute C = A (binary_op) B for BSR matrices that are not
 * necessarily canonical BSR format.  Specifically, this method
 * works even when the input matrices have duplicate and/or
 * unsorted column indices within a given row.
 *
 * Refer to bsr_binop_bsr() for additional information
 *
 * Note:
 *   Output arrays Cp, Cj, and Cx must be preallocated
 *   If nnz(C) is not known a priori, a conservative bound is:
 *          nnz(C) <= nnz(A) + nnz(B)
 *
 * Note:
 *   Input:  A and B column indices are not assumed to be in sorted order
 *   Output: C column indices are not generally in sorted order
 *           C will not contain any duplicate entries or explicit zeros.
 *
 */
template <class I, class T, class T2>
void bsr_binop_bsr_general(const npy_int64 n_brow, const npy_int64 n_bcol,
                           const npy_int64 R,      const npy_int64 C,
                           const I Ap[],   const I Aj[],   const T Ax[],
                           const I Bp[],   const I Bj[],   const T Bx[],
                                 I Cp[],         I Cj[],        T2 Cx[],
                           I (*scan_columns)(I, I, I, npy_intp, I*, T*, T*, I*, T2*))
{
    //Method that works for duplicate and/or unsorted indices
    if (n_brow == 0 || n_bcol == 0) {
        std::fill(Cp, Cp + n_brow + 1, 0);
        return;
    }

    const npy_intp RC = (npy_intp)R*C;

    Cp[0] = 0;
    I nnz = 0;

    std::vector<I>  next(n_bcol,     -1);
    std::vector<T> A_row(n_bcol * RC, 0);   // this approach can be problematic for large R
    std::vector<T> B_row(n_bcol * RC, 0);

    for(npy_int64 i = 0; i < n_brow; i++){
        I head   = -2;
        I length =  0;

        //add a row of A to A_row
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            I j = Aj[jj];

            for(npy_intp n = 0; n < RC; n++)
                A_row[RC*j + n] += Ax[RC*jj + n];

            if(next[j] == -1){
                next[j] = head;
                head = j;
                length++;
            }
        }

        //add a row of B to B_row
        for(I jj = Bp[i]; jj < Bp[i+1]; jj++){
            I j = Bj[jj];

            for(npy_intp n = 0; n < RC; n++)
                B_row[RC*j + n] += Bx[RC*jj + n];

            if(next[j] == -1){
                next[j] = head;
                head = j;
                length++;
            }
        }

        if (length > 0) {
            nnz = scan_columns(head, length, nnz, RC,
                               next.data(), A_row.data(), B_row.data(),
                               Cj, Cx);
        }

        Cp[i + 1] = nnz;
    }
}


/*
 * Compute C = A (binary_op) B for BSR matrices that are in the
 * canonical BSR format.  Specifically, this method requires that
 * the rows of the input matrices are free of duplicate column indices
 * and that the column indices are in sorted order.
 *
 * Refer to bsr_binop_bsr() for additional information
 *
 * Note:
 *   Input:  A and B column indices are assumed to be in sorted order
 *   Output: C column indices will be in sorted order
 *           Cx will not contain any zero entries
 *
 */
template <class I, class T, class T2, class bin_op>
void bsr_binop_bsr_canonical(const npy_int64 n_brow, const npy_int64 n_bcol,
                             const npy_int64 R,      const npy_int64 C,
                             const I Ap[],   const I Aj[],   const T Ax[],
                             const I Bp[],   const I Bj[],   const T Bx[],
                                   I Cp[],         I Cj[],        T2 Cx[],
                             const bin_op& op)
{
    (void)n_bcol;
    const npy_intp RC = (npy_intp)R*C;
    T2 * result = Cx;

    Cp[0] = 0;
    I nnz = 0;

    for(npy_int64 i = 0; i < n_brow; i++){
        I A_pos = Ap[i];
        I B_pos = Bp[i];
        I A_end = Ap[i+1];
        I B_end = Bp[i+1];

        //while not finished with either row
        while(A_pos < A_end && B_pos < B_end){
            I A_j = Aj[A_pos];
            I B_j = Bj[B_pos];

            if(A_j == B_j){
                for(npy_intp n = 0; n < RC; n++){
                    result[n] = op(Ax[RC*A_pos + n], Bx[RC*B_pos + n]);
                }

                if( is_nonzero_block(result,RC) ){
                    Cj[nnz] = A_j;
                    result += RC;
                    nnz++;
                }

                A_pos++;
                B_pos++;
            } else if (A_j < B_j) {
                for(npy_intp n = 0; n < RC; n++){
                    result[n] = op(Ax[RC*A_pos + n], 0);
                }

                if(is_nonzero_block(result,RC)){
                    Cj[nnz] = A_j;
                    result += RC;
                    nnz++;
                }

                A_pos++;
            } else {
                //B_j < A_j
                for(npy_intp n = 0; n < RC; n++){
                    result[n] = op(0, Bx[RC*B_pos + n]);
                }
                if(is_nonzero_block(result,RC)){
                    Cj[nnz] = B_j;
                    result += RC;
                    nnz++;
                }

                B_pos++;
            }
        }

        //tail
        while(A_pos < A_end){
            for(npy_intp n = 0; n < RC; n++){
                result[n] = op(Ax[RC*A_pos + n], 0);
            }

            if(is_nonzero_block(result, RC)){
                Cj[nnz] = Aj[A_pos];
                result += RC;
                nnz++;
            }

            A_pos++;
        }
        while(B_pos < B_end){
            for(npy_intp n = 0; n < RC; n++){
                result[n] = op(0,Bx[RC*B_pos + n]);
            }

            if(is_nonzero_block(result, RC)){
                Cj[nnz] = Bj[B_pos];
                result += RC;
                nnz++;
            }

            B_pos++;
        }

        Cp[i+1] = nnz;
    }
}


/*
 * Compute C = A (binary_op) B for BSR matrices A,B where the column
 * indices with the rows of A and B are known to be sorted.
 *
 *   binary_op(x,y) - binary operator to apply elementwise
 *
 * Input Arguments:
 *   npy_int64 n_brow - number of row blocks in A (and B)
 *   npy_int64 n_bcol - number of column blocks in A (and B)
 *   npy_int64 R      - rows per block
 *   npy_int64 C      - columns per block
 *   I    Ap[n_brow+1] - row pointer
 *   I    Aj[nnz(A)]   - column indices
 *   T    Ax[nnz(A)]   - nonzeros
 *   I    Bp[n_brow+1] - row pointer
 *   I    Bj[nnz(B)]   - column indices
 *   T    Bx[nnz(B)]   - nonzeros
 * Output Arguments:
 *   I    Cp[n_brow+1] - row pointer
 *   I    Cj[nnz(C)]   - column indices
 *   T    Cx[nnz(C)]   - nonzeros
 *
 * Note:
 *   Output arrays Cp, Cj, and Cx must be preallocated
 *   If nnz(C) is not known a priori, a conservative bound is:
 *          nnz(C) <= nnz(A) + nnz(B)
 *
 * Note:
 *   Input:  A and B column indices are not assumed to be in sorted order.
 *   Output: C column indices will be in sorted if both A and B have sorted indices.
 *           Cx will not contain any zero entries
 *
 */
template <class I, class T, class T2, class bin_op>
void bsr_binop_bsr(const npy_int64 n_brow, const npy_int64 n_bcol,
                   const npy_int64 R,      const npy_int64 C,
                   const I Ap[],   const I Aj[],   const T Ax[],
                   const I Bp[],   const I Bj[],   const T Bx[],
                         I Cp[],         I Cj[],        T2 Cx[],
                   const bin_op& op)
{
    static_assert(std::is_empty_v<bin_op>, "Stateful binary_op types not allowed.");
    assert( R > 0 && C > 0);

    if( R == 1 && C == 1 ){
        //use CSR for 1x1 blocksize
        csr_binop_csr(n_brow, n_bcol, Ap, Aj, Ax, Bp, Bj, Bx, Cp, Cj, Cx, op);
    }
    else if ( csr_has_canonical_format(n_brow, Ap, Aj) && csr_has_canonical_format(n_brow, Bp, Bj) ){
        // prefer faster implementation
        bsr_binop_bsr_canonical(n_brow, n_bcol, R, C, Ap, Aj, Ax, Bp, Bj, Bx, Cp, Cj, Cx, op);
    }
    else {
        // slower fallback method
        bsr_binop_bsr_general(n_brow, n_bcol, R, C, Ap, Aj, Ax, Bp, Bj, Bx, Cp, Cj, Cx,
                              &bsr_binop_scan_columns<I, T, T2, bin_op>);
    }
}

/* element-wise binary operations */
template <class I, class T>
void bsr_ne_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    bsr_binop_bsr(n_row,n_col,R,C,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::not_equal_to<T>());
}

template <class I, class T>
void bsr_lt_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    bsr_binop_bsr(n_row,n_col,R,C,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::less<T>());
}

template <class I, class T>
void bsr_gt_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    // Alias: B < A
    bsr_lt_bsr(n_row,n_col,R,C,Bp,Bj,Bx,Ap,Aj,Ax,Cp,Cj,Cx);
}

template <class I, class T>
void bsr_le_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    bsr_binop_bsr(n_row,n_col,R,C,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::less_equal<T>());
}

template <class I, class T>
void bsr_ge_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    // Alias: B <= A
    bsr_le_bsr(n_row,n_col,R,C,Bp,Bj,Bx,Ap,Aj,Ax,Cp,Cj,Cx);
}

template <class I, class T>
void bsr_elmul_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                   const I Ap[], const I Aj[], const T Ax[],
                   const I Bp[], const I Bj[], const T Bx[],
                         I Cp[],       I Cj[],       T Cx[])
{
    bsr_binop_bsr(n_row,n_col,R,C,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::multiplies<T>());
}

template <class I, class T>
void bsr_eldiv_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                   const I Ap[], const I Aj[], const T Ax[],
                   const I Bp[], const I Bj[], const T Bx[],
                         I Cp[],       I Cj[],       T Cx[])
{
    bsr_binop_bsr(n_row,n_col,R,C,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,safe_divides<T>());
}


template <class I, class T>
void bsr_plus_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                  const I Ap[], const I Aj[], const T Ax[],
                  const I Bp[], const I Bj[], const T Bx[],
                        I Cp[],       I Cj[],       T Cx[])
{
    bsr_binop_bsr(n_row,n_col,R,C,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::plus<T>());
}

template <class I, class T>
void bsr_minus_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                   const I Ap[], const I Aj[], const T Ax[],
                   const I Bp[], const I Bj[], const T Bx[],
                         I Cp[],       I Cj[],       T Cx[])
{
    bsr_binop_bsr(n_row,n_col,R,C,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::minus<T>());
}


template <class I, class T>
void bsr_maximum_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                     const I Ap[], const I Aj[], const T Ax[],
                     const I Bp[], const I Bj[], const T Bx[],
                           I Cp[],       I Cj[],       T Cx[])
{
    bsr_binop_bsr(n_row,n_col,R,C,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,maximum<T>());
}

template <class I, class T>
void bsr_minimum_bsr(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 R, const npy_int64 C,
                     const I Ap[], const I Aj[], const T Ax[],
                     const I Bp[], const I Bj[], const T Bx[],
                           I Cp[],       I Cj[],       T Cx[])
{
    bsr_binop_bsr(n_row,n_col,R,C,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,minimum<T>());
}


/*
 * Compute B = A for BSR matrix A, CSR matrix B
 *
 * Input Arguments:
 *   npy_int64 n_brow   - number of block rows in A
 *   npy_int64 n_bcol   - number of block columns in A
 *   npy_int64 R        - row blocksize
 *   npy_int64 C        - column blocksize
 *   I  Ap[n_brow+1]    - block row pointer
 *   I  Aj[nnz(A)]      - block column indices
 *   T  Ax[nnz(A)]      - nonzero blocks
 *
 * Output Arguments:
 *   I  Bp[n_brow*R + 1]- row pointer
 *   I  Bj[nnz(B)]      - column indices
 *   T  Bx[nnz(B)]      - nonzero values
 *
 * Note:
 *   Complexity: Linear. Specifically O(nnz(A) + max(n_row,n_col))
 *   Output arrays must be preallocated
 *
 * Note:
 *   Input:  column indices *are not* assumed to be in sorted order or unique
 *   Output: the block column (unsorted) orders, duplicates,
 *           and explicit zeros are preserved
 *
 */
template <class I, class T>
void bsr_tocsr(const npy_int64 n_brow, const npy_int64 n_bcol,
               const npy_int64 R, const npy_int64 C,
               const I Ap[], const I Aj[], const T Ax[],
                     I Bp[],       I Bj[],       T Bx[])
{
    (void)n_bcol;
    // number of elements per block
    const npy_intp RC = (npy_intp)R * C;
    // nnz
    const I nnz = static_cast<I>(Ap[n_brow] * RC);
    // last element in Bp is always nnz
    Bp[n_brow * R] = nnz;
    // loop for block row
    for(npy_int64 brow = 0; brow < n_brow; brow++){
        // size of block rows
        const I brow_size = Ap[brow + 1] - Ap[brow];
        // size of row in csr
        const npy_int64 row_size = C * brow_size;
        // loop of rows inside block
        for(npy_int64 r = 0; r < R; r++){
            // csr row number
            const npy_int64 row = R * brow + r;
            Bp[row] = static_cast<I>(RC * Ap[brow] + r * row_size);
            // loop for block column
            // block index inside row as loop variable
            for (I bjj = 0; bjj < brow_size; bjj++)
            {
                const I b_ind = Ap[brow] + bjj;
                // block column number
                const I bcol = Aj[b_ind];
                // loop for columns inside block
                for (npy_int64 c = 0; c < C; c++)
                {
                    // bsr data index in Ax
                    // Ax is in C order
                    const npy_intp b_data_ind = RC * b_ind + (npy_intp)C * r + c;
                    // csr column number
                    const I col = static_cast<I>(C * bcol + c);
                    // csr data anc col index in Bj and Bx
                    // start from Bp[row], offset by current bjj*C and c
                    const I data_ind = static_cast<I>(Bp[row] + bjj * C + c);
                    // assign col and data to Bj and Bx
                    Bj[data_ind] = col;
                    Bx[data_ind] = Ax[b_data_ind];
                }
            }
        }
    }
}


template <class I, class T>
void bsr_matvec(const npy_int64 n_brow,
                const npy_int64 n_bcol,
                const npy_int64 R,
                const npy_int64 C,
                const I Ap[],
                const I Aj[],
                const T Ax[],
                const T Xx[],
                      T Yx[])
{
    assert(R > 0 && C > 0);

    if( R == 1 && C == 1 ){
        //use CSR for 1x1 blocksize
        csr_matvec(n_brow, n_bcol, Ap, Aj, Ax, Xx, Yx);
        return;
    }

    const npy_intp RC = (npy_intp)R*C;
    for(npy_int64 i = 0; i < n_brow; i++){
        T * y = Yx + (npy_intp)R * i;
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            const I j = Aj[jj];
            const T * A = Ax + RC * jj;
            const T * x = Xx + (npy_intp)C * j;
            gemv(R, C, A, x, y); // y += A*x
        }
    }
}


/*
 * Compute Y += A*X for BSR matrix A and dense block vectors X,Y
 *
 *
 * Input Arguments:
 *   npy_int64 n_brow       - number of row blocks in A
 *   npy_int64 n_bcol       - number of column blocks in A
 *   npy_int64 n_vecs       - number of column vectors in X and Y
 *   npy_int64 R            - rows per block
 *   npy_int64 C            - columns per block
 *   I  Ap[n_brow+1]        - row pointer
 *   I  Aj[nblks(A)]        - column indices
 *   T  Ax[nnz(A)]          - nonzeros
 *   T  Xx[C*n_bcol,n_vecs] - input vector
 *
 * Output Arguments:
 *   T  Yx[R*n_brow,n_vecs] - output vector
 *
 */
template <class I, class T>
void bsr_matvecs(const npy_int64 n_brow,
                 const npy_int64 n_bcol,
                 const npy_int64 n_vecs,
                 const npy_int64 R,
                 const npy_int64 C,
                 const I Ap[],
                 const I Aj[],
                 const T Ax[],
                 const T Xx[],
                       T Yx[])
{
    assert(R > 0 && C > 0);

    if( R == 1 && C == 1 ){
        //use CSR for 1x1 blocksize
        csr_matvecs(n_brow, n_bcol, n_vecs, Ap, Aj, Ax, Xx, Yx);
        return;
    }

    const npy_intp A_bs = (npy_intp)R*C;      //Ax blocksize
    const npy_intp Y_bs = (npy_intp)n_vecs*R; //Yx blocksize
    const npy_intp X_bs = (npy_intp)C*n_vecs; //Xx blocksize

    for(npy_int64 i = 0; i < n_brow; i++){
        T * y = Yx + Y_bs * i;
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            const I j = Aj[jj];
            const T * A = Ax + A_bs * jj;
            const T * x = Xx + X_bs * j;
            gemm(R, n_vecs, C, A, x, y); // y += A*x
        }
    }
}


#endif
