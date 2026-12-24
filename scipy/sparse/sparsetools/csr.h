#ifndef __CSR_H__
#define __CSR_H__

#include "util.h"

#include <set>
#include <vector>
#include <algorithm>
#include <functional>
#include <limits>
#include <numeric>
#include <type_traits>

#include "dense.h"

template <class I, class T>
struct csr_array {
    const npy_int64 n_row;
    const npy_int64 n_col;
    I *indptr;
    I *indices;
    T *data;
};

/*
 * Extract k-th diagonal of CSR matrix A
 *
 * Input Arguments:
 *   npy_int64  k     - diagonal to extract
 *   npy_int64  n_row - number of rows in A
 *   npy_int64  n_col - number of columns in A
 *   I  Ap[n_row+1]   - row pointer
 *   I  Aj[nnz(A)]    - column indices
 *   T  Ax[nnz(A)]    - nonzeros
 *
 * Output Arguments:
 *   T  Yx[min(n_row,n_col)] - diagonal entries
 *
 * Note:
 *   Output array Yx must be preallocated
 *
 *   Duplicate entries will be summed.
 *
 *   Complexity: Linear.  Specifically O(nnz(A) + min(n_row,n_col))
 *
 */
template <class I, class T>
void csr_diagonal(const npy_int64 k,
                  const npy_int64 n_row,
                  const npy_int64 n_col,
                  const I Ap[],
                  const I Aj[],
                  const T Ax[],
                        T Yx[])
{
    const npy_int64 first_row = (k >= 0) ? 0 : -k;
    const npy_int64 first_col = (k >= 0) ? k : 0;
    const npy_int64 N = std::min(n_row - first_row, n_col - first_col);

    for (npy_int64 i = 0; i < N; ++i) {
        const npy_int64 row = first_row + i;
        const npy_int64 col = first_col + i;
        const I row_begin = Ap[row];
        const I row_end = Ap[row + 1];

        T diag = 0;
        for (I j = row_begin; j < row_end; ++j) {
            if (Aj[j] == col) {
                diag += Ax[j];
            }
        }

        Yx[i] = diag;
    }

}


/*
 * Expand a compressed row pointer into a row array
 *
 * Input Arguments:
 *   npy_int64  n_row - number of rows in A
 *   I  Ap[n_row+1]   - row pointer
 *
 * Output Arguments:
 *   Bi  - row indices
 *
 * Note:
 *   Output array Bi must be preallocated
 *
 * Note:
 *   Complexity: Linear
 *
 */
template <class I>
void expandptr(const npy_int64 n_row,
               const I Ap[],
                     I Bi[])
{
    for(npy_int64 i = 0; i < n_row; i++){
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            Bi[jj] = static_cast<I>(i);
        }
    }
}


/*
 * Scale the rows of a CSR matrix *in place*
 *
 *   A[i,:] *= X[i]
 *
 */
template <class I, class T>
void csr_scale_rows(const npy_int64 n_row,
                    const npy_int64 n_col,
                    const I Ap[],
                    const I Aj[],
                          T Ax[],
                    const T Xx[])
{
    (void)n_col;
    (void)Aj;
    for(npy_int64 i = 0; i < n_row; i++){
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            Ax[jj] *= Xx[i];
        }
    }
}


/*
 * Scale the columns of a CSR matrix *in place*
 *
 *   A[:,i] *= X[i]
 *
 */
template <class I, class T>
void csr_scale_columns(const npy_int64 n_row,
                       const npy_int64 n_col,
                       const I Ap[],
                       const I Aj[],
                             T Ax[],
                       const T Xx[])
{
    (void)n_col;
    const I nnz = Ap[n_row];
    for(I i = 0; i < nnz; i++){
        Ax[i] *= Xx[Aj[i]];
    }
}


/*
 * Compute the number of occupied RxC blocks in a matrix
 *
 * Input Arguments:
 *   npy_int64  n_row - number of rows in A
 *   npy_int64  n_col - number of columns in A
 *   npy_int64  R     - row blocksize
 *   npy_int64  C     - column blocksize
 *   I  Ap[n_row+1]   - row pointer
 *   I  Aj[nnz(A)]    - column indices
 *
 * Output Arguments:
 *   npy_int64  num_blocks - number of blocks
 *
 * Note:
 *   Complexity: Linear
 *
 */
template <class I>
npy_int64 csr_count_blocks(const npy_int64 n_row,
                           const npy_int64 n_col,
                           const npy_int64 R,
                           const npy_int64 C,
                           const I Ap[],
                           const I Aj[])
{
    if (n_row == 0 || n_col == 0) {
        return 0;
    }
    std::vector<I> mask(n_col/C + 1, -1);
    npy_int64 n_blks = 0;
    npy_int64 prev_bi = -1;
    I mark = -1;
    for(npy_int64 i = 0; i < n_row; i++){
        npy_int64 bi = i/R;
        if (bi != prev_bi) {
            prev_bi = bi;
            if (mark == std::numeric_limits<I>::max()) {
                std::fill(mask.begin(), mask.end(), -1);
                mark = 0;
            } else {
                ++mark;
            }
        }
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            npy_int64 bj = Aj[jj]/C;
            if(mask[bj] != mark){
                mask[bj] = mark;
                n_blks++;
            }
        }
    }
    return n_blks;
}


/*
 * Convert a CSR matrix to BSR format
 *
 * Input Arguments:
 *   npy_int64  n_row   - number of rows in A
 *   npy_int64  n_col   - number of columns in A
 *   npy_int64  R       - row blocksize
 *   npy_int64  C       - column blocksize
 *   I  Ap[n_row+1]     - row pointer
 *   I  Aj[nnz(A)]      - column indices
 *   T  Ax[nnz(A)]      - nonzero values
 *
 * Output Arguments:
 *   I  Bp[n_row/R + 1] - block row pointer
 *   I  Bj[nnz(B)]      - column indices
 *   T  Bx[nnz(B)]      - nonzero blocks
 *
 * Note:
 *   Complexity: Linear
 *   Output arrays must be preallocated (with Bx initialized to zero)
 *
 *
 */
template <class I, class T>
void csr_tobsr(const npy_int64 n_row,
               const npy_int64 n_col,
               const npy_int64 R,
               const npy_int64 C,
               const I Ap[],
               const I Aj[],
               const T Ax[],
                     I Bp[],
                     I Bj[],
                     T Bx[])
{
    assert( n_row % R == 0 );
    assert( n_col % C == 0 );

    npy_int64 n_brow = n_row / R;
    if (n_brow == 0 || n_col == 0) {
        std::fill(Bp, Bp + n_brow + 1, 0);
        return;
    }

    std::vector<T*> blocks(n_col/C + 1, (T*)0 );

    const npy_intp RC = (npy_intp)R * C;
    I n_blks = 0;

    Bp[0] = 0;

    for(npy_int64 bi = 0; bi < n_brow; bi++){
        for(npy_int64 r = 0; r < R; r++){
            npy_int64 i = R*bi + r;  //row index
            for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
                npy_int64 j = Aj[jj]; //column index

                npy_int64 bj = j / C;
                npy_int64 c  = j % C;

                if( blocks[bj] == 0 ){
                    blocks[bj] = Bx + RC*n_blks;
                    Bj[n_blks] = static_cast<I>(bj);
                    n_blks++;
                }

                *(blocks[bj] + (npy_intp)C*r + c) += Ax[jj];
            }
        }

        for(I jj = Ap[R*bi]; jj < Ap[R*(bi+1)]; jj++){
            blocks[Aj[jj] / C] = 0;
        }

        Bp[bi+1] = n_blks;
    }
}


/*
 * Compute B += A for CSR matrix A, C-contiguous dense matrix B
 *
 * Input Arguments:
 *   npy_int64  n_row   - number of rows in A
 *   npy_int64  n_col   - number of columns in A
 *   I  Ap[n_row+1]     - row pointer
 *   I  Aj[nnz(A)]      - column indices
 *   T  Ax[nnz(A)]      - nonzero values
 *   T  Bx[n_row*n_col] - dense matrix in row-major order
 *
 */
template <class I, class T>
void csr_todense(const npy_int64 n_row,
                 const npy_int64 n_col,
                 const I Ap[],
                 const I Aj[],
                 const T Ax[],
                       T Bx[])
{
    T * Bx_row = Bx;
    for(npy_int64 i = 0; i < n_row; i++){
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            Bx_row[Aj[jj]] += Ax[jj];
        }
        Bx_row += (npy_intp)n_col;
    }
}


/*
 * Determine whether the CSR column indices are in sorted order.
 *
 * Input Arguments:
 *   npy_int64  n_row   - number of rows in A
 *   I  Ap[n_row+1]     - row pointer
 *   I  Aj[nnz(A)]      - column indices
 *
 */
template <class I>
bool csr_has_sorted_indices(const npy_int64 n_row,
                            const I Ap[],
                            const I Aj[])
{
  for(npy_int64 i = 0; i < n_row; i++){
      for(I jj = Ap[i]; jj < Ap[i+1] - 1; jj++){
          if(Aj[jj] > Aj[jj+1]){
              return false;
          }
      }
  }
  return true;
}



/*
 * Determine whether the matrix structure is canonical CSR.
 * Canonical CSR implies that column indices within each row
 * are (1) sorted and (2) unique.  Matrices that meet these
 * conditions facilitate faster matrix computations.
 *
 * Input Arguments:
 *   npy_int64  n_row   - number of rows in A
 *   I  Ap[n_row+1]     - row pointer
 *   I  Aj[nnz(A)]      - column indices
 *
 */
template <class I>
bool csr_has_canonical_format(const npy_int64 n_row,
                              const I Ap[],
                              const I Aj[])
{
    for(npy_int64 i = 0; i < n_row; i++){
        if (Ap[i] > Ap[i+1])
            return false;
        for(I jj = Ap[i] + 1; jj < Ap[i+1]; jj++){
            if( !(Aj[jj-1] < Aj[jj]) ){
                return false;
            }
        }
    }
    return true;
}


template< class T1, class T2 >
bool kv_pair_less(const std::pair<T1,T2>& x, const std::pair<T1,T2>& y){
    return x.first < y.first;
}

/*
 * Sort CSR column indices inplace
 *
 * Input Arguments:
 *   npy_int64  n_row   - number of rows in A
 *   I  Ap[n_row+1]     - row pointer
 *   I  Aj[nnz(A)]      - column indices
 *   T  Ax[nnz(A)]      - nonzeros
 *
 */
template<class I, class T>
void csr_sort_indices(const npy_int64 n_row,
                      const I Ap[],
                            I Aj[],
                            T Ax[])
{
    std::vector< std::pair<I,T> > temp;

    for(npy_int64 i = 0; i < n_row; i++){
        I row_start = Ap[i];
        I row_end   = Ap[i+1];

        temp.resize(row_end - row_start);
        for (I jj = row_start, n = 0; jj < row_end; jj++, n++){
            temp[n].first  = Aj[jj];
            temp[n].second = Ax[jj];
        }

        std::sort(temp.begin(),temp.end(),kv_pair_less<I,T>);

        for(I jj = row_start, n = 0; jj < row_end; jj++, n++){
            Aj[jj] = temp[n].first;
            Ax[jj] = temp[n].second;
        }
    }
}




/*
 * Compute B = A for CSR matrix A, CSC matrix B
 *
 * Also, with the appropriate arguments can also be used to:
 *   - compute B = A^t for CSR matrix A, CSR matrix B
 *   - compute B = A^t for CSC matrix A, CSC matrix B
 *   - convert CSC->CSR
 *
 * Input Arguments:
 *   npy_int64  n_row - number of rows in A
 *   npy_int64  n_col - number of columns in A
 *   I  Ap[n_row+1]   - row pointer
 *   I  Aj[nnz(A)]    - column indices
 *   T  Ax[nnz(A)]    - nonzeros
 *
 * Output Arguments:
 *   I  Bp[n_col+1] - column pointer
 *   I  Bi[nnz(A)]  - row indices
 *   T  Bx[nnz(A)]  - nonzeros
 *
 * Note:
 *   Output arrays Bp, Bi, Bx must be preallocated
 *
 * Note:
 *   Input:  column indices *are not* assumed to be in sorted order
 *   Output: row indices *will be* in sorted order
 *
 *   Complexity: Linear.  Specifically O(nnz(A) + max(n_row,n_col))
 *
 */
template <class I, class T>
void csr_tocsc(const npy_int64 n_row,
               const npy_int64 n_col,
               const I Ap[],
               const I Aj[],
               const T Ax[],
                     I Bp[],
                     I Bi[],
                     T Bx[])
{
    const I nnz = Ap[n_row];

    //compute number of non-zero entries per column of A
    std::fill(Bp, Bp + n_col, 0);

    for (I n = 0; n < nnz; n++){
        Bp[Aj[n]]++;
    }

    //cumsum the nnz per column to get Bp[]
    I cumsum = 0;
    for(npy_int64 col = 0; col < n_col; col++){
        I temp  = Bp[col];
        Bp[col] = cumsum;
        cumsum += temp;
    }
    Bp[n_col] = nnz;

    for(npy_int64 row = 0; row < n_row; row++){
        for(I jj = Ap[row]; jj < Ap[row+1]; jj++){
            I col  = Aj[jj];
            I dest = Bp[col];

            Bi[dest] = static_cast<I>(row);
            Bx[dest] = Ax[jj];

            Bp[col]++;
        }
    }

    I last = 0;
    for(npy_int64 col = 0; col <= n_col; col++){
        I temp  = Bp[col];
        Bp[col] = last;
        last    = temp;
    }
}



/*
 * Compute B = A for CSR matrix A, ELL matrix B
 *
 * Input Arguments:
 *   npy_int64  n_row      - number of rows in A
 *   npy_int64  n_col      - number of columns in A
 *   I  Ap[n_row+1]        - row pointer
 *   I  Aj[nnz(A)]         - column indices
 *   T  Ax[nnz(A)]         - nonzeros
 *   npy_int64  row_length - maximum nnz in a row of A
 *
 * Output Arguments:
 *   I  Bj[n_row * row_length]  - column indices
 *   T  Bx[n_row * row_length]  - nonzeros
 *
 * Note:
 *   Output arrays Bj, Bx must be preallocated
 *   Duplicate entries in A are not merged.
 *   Explicit zeros in A are carried over to B.
 *   Rows with fewer than row_length columns are padded with zeros.
 *
 */
template <class I, class T>
void csr_toell(const npy_int64 n_row,
               const npy_int64 n_col,
               const I Ap[],
               const I Aj[],
               const T Ax[],
               const npy_int64 row_length,
                     I Bj[],
                     T Bx[])
{
    (void)n_col;
    const npy_intp ell_nnz = (npy_intp)row_length * n_row;
    std::fill(Bj, Bj + ell_nnz, 0);
    std::fill(Bx, Bx + ell_nnz, 0);

    for(npy_int64 i = 0; i < n_row; i++){
        I * Bj_row = Bj + (npy_intp)row_length * i;
        T * Bx_row = Bx + (npy_intp)row_length * i;
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            *Bj_row = Aj[jj];
            *Bx_row = Ax[jj];
            Bj_row++;
            Bx_row++;
        }
    }
}


/*
 * Compute C = A*B for CSR matrices A,B
 *
 *
 * Input Arguments:
 *   I  n_row       - number of rows in A
 *   I  n_col       - number of columns in B (hence C is n_row by n_col)
 *   I  Ap[n_row+1] - row pointer
 *   I  Aj[nnz(A)]  - column indices
 *   T  Ax[nnz(A)]  - nonzeros
 *   I  Bp[?]       - row pointer
 *   I  Bj[nnz(B)]  - column indices
 *   T  Bx[nnz(B)]  - nonzeros
 * Output Arguments:
 *   I  Cp[n_row+1] - row pointer
 *   I  Cj[nnz(C)]  - column indices
 *   T  Cx[nnz(C)]  - nonzeros
 *
 * Note:
 *   Output arrays Cp, Cj, and Cx must be preallocated.
 *   In order to find the appropriate type for T, csr_matmat_maxnnz can be used
 *   to find nnz(C).
 *
 * Note:
 *   Input:  A and B column indices *are not* assumed to be in sorted order
 *   Output: C column indices *are not* assumed to be in sorted order
 *           Cx will not contain any zero entries
 *
 *   Complexity: O(n_row*K^2 + max(n_row,n_col))
 *                 where K is the maximum nnz in a row of A
 *                 and column of B.
 *
 *
 *  This is an implementation of the SMMP algorithm:
 *
 *    "Sparse Matrix Multiplication Package (SMMP)"
 *      Randolph E. Bank and Craig C. Douglas
 *
 *    http://citeseer.ist.psu.edu/445062.html
 *    http://www.mgnet.org/~douglas/ccd-codes.html
 *
 */

/*
 * Compute the number of non-zeroes (nnz) in the result of C = A * B.
 *
 */
template <class I>
npy_intp csr_matmat_maxnnz(const npy_int64 n_row,
                           const npy_int64 n_col,
                           const I Ap[],
                           const I Aj[],
                           const I Bp[],
                           const I Bj[])
{
    if (n_row == 0 || n_col == 0) {
        return 0;
    }
    // method that uses O(n) temp storage
    std::vector<I> mask(n_col, -1);

    npy_intp nnz = 0;
    I mark = 0;
    for(npy_int64 i = 0; i < n_row; i++){
        npy_intp row_nnz = 0;

        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            I j = Aj[jj];
            for(I kk = Bp[j]; kk < Bp[j+1]; kk++){
                I k = Bj[kk];
                if(mask[k] != mark){
                    mask[k] = mark;
                    row_nnz++;
                }
            }
        }

        npy_intp next_nnz = nnz + row_nnz;

        if (row_nnz > NPY_MAX_INTP - nnz) {
            /*
             * Index overflowed. Note that row_nnz <= n_col and cannot overflow
             */
            throw std::overflow_error("nnz of the result is too large");
        }

        nnz = next_nnz;

        if (mark == std::numeric_limits<I>::max()) {
            std::fill(mask.begin(), mask.end(), -1);
            mark = 0;
        } else {
            ++mark;
        }
    }

    return nnz;
}

/*
 * Compute CSR entries for matrix C = A*B.
 *
 */
template <class I, class T>
void csr_matmat(const npy_int64 n_row,
                const npy_int64 n_col,
                const I Ap[],
                const I Aj[],
                const T Ax[],
                const I Bp[],
                const I Bj[],
                const T Bx[],
                      I Cp[],
                      I Cj[],
                      T Cx[])
{
    if (n_row == 0 || n_col == 0) {
        std::fill(Cp, Cp + n_row + 1, 0);
        return;
    }

    std::vector<I> next(n_col,-1);
    std::vector<T> sums(n_col, 0);

    I nnz = 0;

    Cp[0] = 0;

    for(npy_int64 i = 0; i < n_row; i++){
        I head   = -2;
        I length =  0;

        I jj_start = Ap[i];
        I jj_end   = Ap[i+1];
        for(I jj = jj_start; jj < jj_end; jj++){
            I j = Aj[jj];
            T v = Ax[jj];

            I kk_start = Bp[j];
            I kk_end   = Bp[j+1];
            for(I kk = kk_start; kk < kk_end; kk++){
                I k = Bj[kk];

                sums[k] += v*Bx[kk];

                if(next[k] == -1){
                    next[k] = head;
                    head  = k;
                    length++;
                }
            }
        }

        for(I jj = 0; jj < length; jj++){

            if(sums[head] != 0){
                Cj[nnz] = head;
                Cx[nnz] = sums[head];
                nnz++;
            }

            I temp = head;
            head = next[head];

            next[temp] = -1; //clear arrays
            sums[temp] =  0;
        }

        Cp[i+1] = nnz;
    }
}

template <class I, class T, class T2, class binary_op>
I csr_binop_scan_columns(I head, const I length, I nnz, I* next, T* A_row, T* B_row, I* Cj, T2* Cx) {
    const binary_op op{};
    // scan through columns where A or B has
    // contributed a non-zero entry
    for(I jj = 0; jj < length; jj++){
        T2 result = op(A_row[head], B_row[head]);

        if(result != 0){
            Cj[nnz] = head;
            Cx[nnz] = result;
            nnz++;
        }

        I temp = head;
        head = next[head];

        next[temp]  = -1;
        A_row[temp] =  0;
        B_row[temp] =  0;
    }
    return nnz;
}

/*
 * Compute C = A (binary_op) B for CSR matrices that are not
 * necessarily canonical CSR format.  Specifically, this method
 * works even when the input matrices have duplicate and/or
 * unsorted column indices within a given row.
 *
 * Refer to csr_binop_csr() for additional information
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
void csr_binop_csr_general(csr_array<const I, const T> A,
                           csr_array<const I, const T> B,
                           csr_array<I, T2> C,
                           I (*scan_columns)(I, I, I, I*, T*, T*, I*, T2*))
{
    //Method that works for duplicate and/or unsorted indices
    if (C.n_row == 0 || C.n_col == 0) {
        std::fill(C.indptr, C.indptr + C.n_row + 1, 0);
        return;
    }

    std::vector<I>  next(C.n_col,-1);
    std::vector<T> A_row(C.n_col, 0);
    std::vector<T> B_row(C.n_col, 0);

    I nnz = 0;
    C.indptr[0] = 0;

    for(npy_int64 i = 0; i < C.n_row; i++){
        I head   = -2;
        I length =  0;

        //add a row of A to A_row
        I i_start = A.indptr[i];
        I i_end   = A.indptr[i+1];
        for(I jj = i_start; jj < i_end; jj++){
            I j = A.indices[jj];

            A_row[j] += A.data[jj];

            if(next[j] == -1){
                next[j] = head;
                head = j;
                length++;
            }
        }

        //add a row of B to B_row
        i_start = B.indptr[i];
        i_end   = B.indptr[i+1];
        for(I jj = i_start; jj < i_end; jj++){
            I j = B.indices[jj];

            B_row[j] += B.data[jj];

            if(next[j] == -1){
                next[j] = head;
                head = j;
                length++;
            }
        }

        if (length > 0) {
            nnz = scan_columns(head, length, nnz, next.data(), A_row.data(), B_row.data(), C.indices, C.data);
        }

        C.indptr[i + 1] = nnz;
    }
}



/*
 * Compute C = A (binary_op) B for CSR matrices that are in the
 * canonical CSR format.  Specifically, this method requires that
 * the rows of the input matrices are free of duplicate column indices
 * and that the column indices are in sorted order.
 *
 * Refer to csr_binop_csr() for additional information
 *
 * Note:
 *   Input:  A.indices and B.indices are assumed to be in sorted order
 *   Output: C.indices will be in sorted order
 *           C.data will not contain any zero entries
 *
 */
template <class I, class T, class T2, class binary_op>
void csr_binop_csr_canonical(csr_array<const I, const T> A,
                             csr_array<const I, const T> B,
                             csr_array<I,T2> C,
                             const binary_op& op)
{
    //Method that works for canonical CSR matrices

    C.indptr[0] = 0;
    I nnz = 0;

    for(npy_int64 i = 0; i < C.n_row; i++){
        I A_pos = A.indptr[i];
        I B_pos = B.indptr[i];
        I A_end = A.indptr[i+1];
        I B_end = B.indptr[i+1];

        //while not finished with either row
        while(A_pos < A_end && B_pos < B_end){
            I A_j = A.indices[A_pos];
            I B_j = B.indices[B_pos];

            if(A_j == B_j){
                T2 result = op(A.data[A_pos],B.data[B_pos]);
                if(result != 0){
                    C.indices[nnz] = A_j;
                    C.data[nnz] = result;
                    nnz++;
                }
                A_pos++;
                B_pos++;
            } else if (A_j < B_j) {
                T2 result = op(A.data[A_pos],0);
                if (result != 0){
                    C.indices[nnz] = A_j;
                    C.data[nnz] = result;
                    nnz++;
                }
                A_pos++;
            } else {
                //B_j < A_j
                T2 result = op(0,B.data[B_pos]);
                if (result != 0){
                    C.indices[nnz] = B_j;
                    C.data[nnz] = result;
                    nnz++;
                }
                B_pos++;
            }
        }

        //tail
        while(A_pos < A_end){
            T2 result = op(A.data[A_pos],0);
            if (result != 0){
                C.indices[nnz] = A.indices[A_pos];
                C.data[nnz] = result;
                nnz++;
            }
            A_pos++;
        }
        while(B_pos < B_end){
            T2 result = op(0,B.data[B_pos]);
            if (result != 0){
                C.indices[nnz] = B.indices[B_pos];
                C.data[nnz] = result;
                nnz++;
            }
            B_pos++;
        }

        C.indptr[i+1] = nnz;
    }
}

/*
 * Compute C = A (binary_op) B for CSR matrices A,B where the column
 * indices with the rows of A and B are known to be sorted.
 *
 *   binary_op(x,y) - binary operator to apply elementwise
 *
 * Input Arguments:
 *   npy_int64 n_row  - number of rows in A (and B)
 *   npy_int64 n_col  - number of columns in A (and B)
 *   I    Ap[n_row+1] - row pointer
 *   I    Aj[nnz(A)]  - column indices
 *   T    Ax[nnz(A)]  - nonzeros
 *   I    Bp[n_row+1] - row pointer
 *   I    Bj[nnz(B)]  - column indices
 *   T    Bx[nnz(B)]  - nonzeros
 * Output Arguments:
 *   I    Cp[n_row+1] - row pointer
 *   I    Cj[nnz(C)]  - column indices
 *   T    Cx[nnz(C)]  - nonzeros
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
template <class I, class T, class T2, class binary_op>
void csr_binop_csr(const npy_int64 n_row,
                   const npy_int64 n_col,
                   const I Ap[],
                   const I Aj[],
                   const T Ax[],
                   const I Bp[],
                   const I Bj[],
                   const T Bx[],
                         I Cp[],
                         I Cj[],
                         T2 Cx[],
                   const binary_op& op)
{
    static_assert(std::is_empty_v<binary_op>, "Stateful binary_op types not allowed.");
    csr_array<const I, const T> A = {n_row, n_col, Ap, Aj, Ax};
    csr_array<const I, const T> B = {n_row, n_col, Bp, Bj, Bx};
    csr_array<I,T2> C = {n_row, n_col, Cp, Cj, Cx};
    if (csr_has_canonical_format(n_row,Ap,Aj) && csr_has_canonical_format(n_row,Bp,Bj)) {
        csr_binop_csr_canonical(A, B, C, op);
    } else {
        csr_binop_csr_general(A, B, C, &csr_binop_scan_columns<I, T, T2, binary_op>);
    }
}

/* element-wise binary operations*/
template <class I, class T>
void csr_ne_csr(const npy_int64 n_row, const npy_int64 n_col,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    csr_binop_csr(n_row,n_col,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::not_equal_to<T>());
}

template <class I, class T>
void csr_lt_csr(const npy_int64 n_row, const npy_int64 n_col,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    csr_binop_csr(n_row,n_col,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::less<T>());
}

template <class I, class T>
void csr_gt_csr(const npy_int64 n_row, const npy_int64 n_col,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    // Alias: B < A
    csr_lt_csr(n_row,n_col,Bp,Bj,Bx,Ap,Aj,Ax,Cp,Cj,Cx);
}

template <class I, class T>
void csr_le_csr(const npy_int64 n_row, const npy_int64 n_col,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    csr_binop_csr(n_row,n_col,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::less_equal<T>());
}

template <class I, class T>
void csr_ge_csr(const npy_int64 n_row, const npy_int64 n_col,
                const I Ap[], const I Aj[], const T Ax[],
                const I Bp[], const I Bj[], const T Bx[],
                      I Cp[],       I Cj[], npy_bool_wrapper Cx[])
{
    // Alias: B <= A
    csr_le_csr(n_row,n_col,Bp,Bj,Bx,Ap,Aj,Ax,Cp,Cj,Cx);
}

template <class I, class T>
void csr_elmul_csr(const npy_int64 n_row, const npy_int64 n_col,
                   const I Ap[], const I Aj[], const T Ax[],
                   const I Bp[], const I Bj[], const T Bx[],
                         I Cp[],       I Cj[],       T Cx[])
{
    csr_binop_csr(n_row,n_col,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::multiplies<T>());
}

template <class I, class T>
void csr_eldiv_csr(const npy_int64 n_row, const npy_int64 n_col,
                   const I Ap[], const I Aj[], const T Ax[],
                   const I Bp[], const I Bj[], const T Bx[],
                         I Cp[],       I Cj[],       T Cx[])
{
    csr_binop_csr(n_row,n_col,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,safe_divides<T>());
}


template <class I, class T>
void csr_plus_csr(const npy_int64 n_row, const npy_int64 n_col,
                  const I Ap[], const I Aj[], const T Ax[],
                  const I Bp[], const I Bj[], const T Bx[],
                        I Cp[],       I Cj[],       T Cx[])
{
    csr_binop_csr(n_row,n_col,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::plus<T>());
}

template <class I, class T>
void csr_minus_csr(const npy_int64 n_row, const npy_int64 n_col,
                   const I Ap[], const I Aj[], const T Ax[],
                   const I Bp[], const I Bj[], const T Bx[],
                         I Cp[],       I Cj[],       T Cx[])
{
    csr_binop_csr(n_row,n_col,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,std::minus<T>());
}

template <class I, class T>
void csr_maximum_csr(const npy_int64 n_row, const npy_int64 n_col,
                     const I Ap[], const I Aj[], const T Ax[],
                     const I Bp[], const I Bj[], const T Bx[],
                           I Cp[],       I Cj[],       T Cx[])
{
    csr_binop_csr(n_row,n_col,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,maximum<T>());
}

template <class I, class T>
void csr_minimum_csr(const npy_int64 n_row, const npy_int64 n_col,
                     const I Ap[], const I Aj[], const T Ax[],
                     const I Bp[], const I Bj[], const T Bx[],
                           I Cp[],       I Cj[],       T Cx[])
{
    csr_binop_csr(n_row,n_col,Ap,Aj,Ax,Bp,Bj,Bx,Cp,Cj,Cx,minimum<T>());
}


/*
 * Sum together duplicate column entries in each row of CSR matrix A
 *
 *
 * Input Arguments:
 *   npy_int64 n_row  - number of rows in A (and B)
 *   npy_int64 n_col  - number of columns in A (and B)
 *   I    Ap[n_row+1] - row pointer
 *   I    Aj[nnz(A)]  - column indices
 *   T    Ax[nnz(A)]  - nonzeros
 *
 * Note:
 *   The column indices within each row must be in sorted order.
 *   Explicit zeros are retained.
 *   Ap, Aj, and Ax will be modified *inplace*
 *
 */
template <class I, class T>
void csr_sum_duplicates(const npy_int64 n_row,
                        const npy_int64 n_col,
                              I Ap[],
                              I Aj[],
                              T Ax[])
{
    (void)n_col;
    I nnz = 0;
    I row_end = 0;
    for(npy_int64 i = 0; i < n_row; i++){
        I jj = row_end;
        row_end = Ap[i+1];
        while( jj < row_end ){
            I j = Aj[jj];
            T x = Ax[jj];
            jj++;
            while( jj < row_end && Aj[jj] == j ){
                x += Ax[jj];
                jj++;
            }
            Aj[nnz] = j;
            Ax[nnz] = x;
            nnz++;
        }
        Ap[i+1] = nnz;
    }
}

/*
 * Eliminate zero entries from CSR matrix A
 *
 *
 * Input Arguments:
 *   npy_int64 n_row  - number of rows in A (and B)
 *   npy_int64 n_col  - number of columns in A (and B)
 *   I    Ap[n_row+1] - row pointer
 *   I    Aj[nnz(A)]  - column indices
 *   T    Ax[nnz(A)]  - nonzeros
 *
 * Note:
 *   Ap, Aj, and Ax will be modified *inplace*
 *
 */
template <class I, class T>
void csr_eliminate_zeros(const npy_int64 n_row,
                         const npy_int64 n_col,
                               I Ap[],
                               I Aj[],
                               T Ax[])
{
    (void)n_col;
    I nnz = 0;
    I row_end = 0;
    for(npy_int64 i = 0; i < n_row; i++){
        I jj = row_end;
        row_end = Ap[i+1];
        while( jj < row_end ){
            I j = Aj[jj];
            T x = Ax[jj];
            if(x != 0){
                Aj[nnz] = j;
                Ax[nnz] = x;
                nnz++;
            }
            jj++;
        }
        Ap[i+1] = nnz;
    }
}



/*
 * Compute Y += A*X for CSR matrix A and dense vectors X,Y
 *
 *
 * Input Arguments:
 *   npy_int64  n_row - number of rows in A
 *   npy_int64  n_col - number of columns in A
 *   I  Ap[n_row+1]   - row pointer
 *   I  Aj[nnz(A)]    - column indices
 *   T  Ax[nnz(A)]    - nonzeros
 *   T  Xx[n_col]     - input vector
 *
 * Output Arguments:
 *   T  Yx[n_row]     - output vector
 *
 * Note:
 *   Output array Yx must be preallocated
 *
 *   Complexity: Linear.  Specifically O(nnz(A) + n_row)
 *
 */
template <class I, class T>
void csr_matvec(const npy_int64 n_row,
                const npy_int64 n_col,
                const I Ap[],
                const I Aj[],
                const T Ax[],
                const T Xx[],
                      T Yx[])
{
    (void)n_col;
    for(npy_int64 i = 0; i < n_row; i++){
        T sum = Yx[i];
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            sum += Ax[jj] * Xx[Aj[jj]];
        }
        Yx[i] = sum;
    }
}


/*
 * Compute Y += A*X for CSR matrix A and dense block vectors X,Y
 *
 *
 * Input Arguments:
 *   npy_int64  n_row    - number of rows in A
 *   npy_int64  n_col    - number of columns in A
 *   npy_int64  n_vecs   - number of column vectors in X and Y
 *   I  Ap[n_row+1]      - row pointer
 *   I  Aj[nnz(A)]       - column indices
 *   T  Ax[nnz(A)]       - nonzeros
 *   T  Xx[n_col,n_vecs] - input vector
 *
 * Output Arguments:
 *   T  Yx[n_row,n_vecs] - output vector
 *
 */
template <class I, class T>
void csr_matvecs(const npy_int64 n_row,
                 const npy_int64 n_col,
                 const npy_int64 n_vecs,
                 const I Ap[],
                 const I Aj[],
                 const T Ax[],
                 const T Xx[],
                       T Yx[])
{
    (void)n_col;
    for(npy_int64 i = 0; i < n_row; i++){
        T * y = Yx + (npy_intp)n_vecs * i;
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            const I j = Aj[jj];
            const T a = Ax[jj];
            const T * x = Xx + (npy_intp)n_vecs * j;
            axpy(n_vecs, a, x, y);
        }
    }
}




template<class I, class T>
void get_csr_submatrix(const npy_int64 n_row,
                       const npy_int64 n_col,
                       const I Ap[],
                       const I Aj[],
                       const T Ax[],
                       const npy_int64 ir0,
                       const npy_int64 ir1,
                       const npy_int64 ic0,
                       const npy_int64 ic1,
                       std::vector<I>* Bp,
                       std::vector<I>* Bj,
                       std::vector<T>* Bx)
{
    (void)n_row;
    (void)n_col;
    const npy_int64 new_n_row = ir1 - ir0;
    //const npy_int64 new_n_col = ic1 - ic0;  //currently unused
    I new_nnz = 0;
    I kk = 0;

    // Count nonzeros total/per row.
    for(npy_int64 i = 0; i < new_n_row; i++){
        I row_start = Ap[ir0+i];
        I row_end   = Ap[ir0+i+1];

        for(I jj = row_start; jj < row_end; jj++){
            if ((Aj[jj] >= ic0) && (Aj[jj] < ic1)) {
                new_nnz++;
            }
        }
    }

    // Allocate.
    Bp->resize(new_n_row+1);
    Bj->resize(new_nnz);
    Bx->resize(new_nnz);

    // Assign.
    (*Bp)[0] = 0;
    for(npy_int64 i = 0; i < new_n_row; i++){
        I row_start = Ap[ir0+i];
        I row_end   = Ap[ir0+i+1];

        for(I jj = row_start; jj < row_end; jj++){
            if ((Aj[jj] >= ic0) && (Aj[jj] < ic1)) {
                (*Bj)[kk] = static_cast<I>(Aj[jj] - ic0);
                (*Bx)[kk] = Ax[jj];
                kk++;
            }
        }
        (*Bp)[i+1] = kk;
    }
}


/*
 * Slice rows given as an array of indices.
 *
 * Input Arguments:
 *   npy_int64 n_row_idx - number of row indices
 *   I  rows[n_row_idx]  - row indices for indexing
 *   I  Ap[n_row+1]      - row pointer
 *   I  Aj[nnz(A)]       - column indices
 *   T  Ax[nnz(A)]       - data
 *
 * Output Arguments:
 *   I  Bj - new column indices
 *   T  Bx - new data
 *
 */
template<class I, class T>
void csr_row_index(const npy_int64 n_row_idx,
                   const I rows[],
                   const I Ap[],
                   const I Aj[],
                   const T Ax[],
                   I Bj[],
                   T Bx[])
{
    for(npy_int64 i = 0; i < n_row_idx; i++){
        const I row = rows[i];
        const I row_start = Ap[row];
        const I row_end   = Ap[row+1];
        Bj = std::copy(Aj + row_start, Aj + row_end, Bj);
        Bx = std::copy(Ax + row_start, Ax + row_end, Bx);
    }
}


/*
 * Slice rows given as a (start, stop, step) tuple.
 *
 * Input Arguments:
 *   npy_int64 start
 *   npy_int64 stop
 *   npy_int64 step
 *   I  Ap[N+1]    - row pointer
 *   I  Aj[nnz(A)] - column indices
 *   T  Ax[nnz(A)] - data
 *
 * Output Arguments:
 *   I  Bj - new column indices
 *   T  Bx - new data
 *
 */
template<class I, class T>
void csr_row_slice(const npy_int64 start,
                   const npy_int64 stop,
                   const npy_int64 step,
                   const I Ap[],
                   const I Aj[],
                   const T Ax[],
                   I Bj[],
                   T Bx[])
{
    if (step > 0) {
        for(npy_int64 row = start; row < stop; row += step){
            const I row_start = Ap[row];
            const I row_end   = Ap[row+1];
            Bj = std::copy(Aj + row_start, Aj + row_end, Bj);
            Bx = std::copy(Ax + row_start, Ax + row_end, Bx);
        }
    } else {
        for(npy_int64 row = start; row > stop; row += step){
            const I row_start = Ap[row];
            const I row_end   = Ap[row+1];
            Bj = std::copy(Aj + row_start, Aj + row_end, Bj);
            Bx = std::copy(Ax + row_start, Ax + row_end, Bx);
        }
    }
}


/*
 * Slice columns given as an array of indices (pass 1).
 * This pass counts idx entries and computes a new indptr.
 *
 * Input Arguments:
 *   npy_int64 n_idx   - number of indices to slice
 *   I  col_idxs[n_idx] - indices to slice
 *   npy_int64 n_row   - major axis dimension
 *   npy_int64 n_col   - minor axis dimension
 *   I  Ap[n_row+1]     - indptr
 *   I  Aj[nnz(A)]      - indices
 *
 * Output Arguments:
 *   I  col_offsets[n_col] - cumsum of index repeats
 *   I  Bp[n_row+1]        - new indptr
 *
 */
template<class I>
void csr_column_index1(const npy_int64 n_idx,
                       const I col_idxs[],
                       const npy_int64 n_row,
                       const npy_int64 n_col,
                       const I Ap[],
                       const I Aj[],
                       I col_offsets[],
                       I Bp[])
{
    // bincount(col_idxs)
    for(npy_int64 jj = 0; jj < n_idx; jj++){
        const I j = col_idxs[jj];
        col_offsets[j]++;
    }

    // Compute new indptr
    I new_nnz = 0;
    Bp[0] = 0;
    for(npy_int64 i = 0; i < n_row; i++){
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            new_nnz += col_offsets[Aj[jj]];
        }
        Bp[i+1] = new_nnz;
    }

    // cumsum in-place
    for(npy_int64 j = 1; j < n_col; j++){
        col_offsets[j] += col_offsets[j - 1];
    }
}


/*
 * Slice columns given as an array of indices (pass 2).
 * This pass populates indices/data entries for selected columns.
 *
 * Input Arguments:
 *   I  col_order[n_idx]   - order of col indices
 *   I  col_offsets[n_col] - cumsum of col index counts
 *   npy_int64 nnz         - nnz(A)
 *   I  Aj[nnz(A)]         - column indices
 *   T  Ax[nnz(A)]         - data
 *
 * Output Arguments:
 *   I  Bj[nnz(B)] - new column indices
 *   T  Bx[nnz(B)] - new data
 *
 */
template<class I, class T>
void csr_column_index2(const I col_order[],
                       const I col_offsets[],
                       const npy_int64 nnz,
                       const I Aj[],
                       const T Ax[],
                       I Bj[],
                       T Bx[])
{
    I n = 0;
    for(npy_int64 jj = 0; jj < nnz; jj++){
        const I j = Aj[jj];
        const I offset = col_offsets[j];
        const I prev_offset = j == 0 ? 0 : col_offsets[j-1];
        if (offset != prev_offset) {
            const T v = Ax[jj];
            for(I k = prev_offset; k < offset; k++){
                Bj[n] = col_order[k];
                Bx[n] = v;
                n++;
            }
        }
    }
}


/*
 * Count the number of occupied diagonals in CSR matrix A
 *
 * Input Arguments:
 *   npy_int64 n_row   - number of rows in A
 *   I  Ap[n_row+1]    - row pointer
 *   I  Aj[nnz(A)]     - column indices
 *
 */
template <class I>
npy_int64 csr_count_diagonals(const npy_int64 n_row,
                              const I Ap[],
                              const I Aj[])
{
    std::set<npy_int64> diagonals;

    for(npy_int64 i = 0; i < n_row; i++){
        for(I jj = Ap[i]; jj < Ap[i+1]; jj++){
            diagonals.insert(npy_int64(Aj[jj]) - i);
        }
    }
    return static_cast<npy_int64>(diagonals.size());
}


/*
 * Sample the matrix at specific locations
 *
 * Determine the matrix value for each row,col pair
 *    Bx[n] = A(Bi[n],Bj[n])
 *
 * Input Arguments:
 *   npy_int64 n_row     - number of rows in A
 *   npy_int64 n_col     - number of columns in A
 *   I  Ap[n_row+1]      - row pointer
 *   I  Aj[nnz(A)]       - column indices
 *   T  Ax[nnz(A)]       - nonzeros
 *   npy_int64 n_samples - number of samples
 *   I  Bi[N]            - sample rows
 *   I  Bj[N]            - sample columns
 *
 * Output Arguments:
 *   T  Bx[N]            - sample values
 *
 * Note:
 *   Output array Bx must be preallocated
 *
 *   Complexity: varies
 *
 *   TODO handle other cases with asymptotically optimal method
 *
 */
template <class I, class T>
void csr_sample_values(const npy_int64 n_row,
                       const npy_int64 n_col,
                       const I Ap[],
                       const I Aj[],
                       const T Ax[],
                       const npy_int64 n_samples,
                       const I Bi[],
                       const I Bj[],
                             T Bx[])
{
    // ideally we'd do the following
    // Case 1: A is canonical and B is sorted by row and column
    //   -> special purpose csr_binop_csr() (optimized form)
    // Case 2: A is canonical and B is unsorted and max(log(Ap[i+1] - Ap[i])) > log(num_samples)
    //   -> do binary searches for each sample
    // Case 3: A is canonical and B is unsorted and max(log(Ap[i+1] - Ap[i])) < log(num_samples)
    //   -> sort B by row and column and use Case 1
    // Case 4: A is not canonical and num_samples ~ nnz
    //   -> special purpose csr_binop_csr() (general form)
    // Case 5: A is not canonical and num_samples << nnz
    //   -> do linear searches for each sample

    const I nnz = Ap[n_row];

    const I threshold = nnz / 10; // constant is arbitrary

    if (n_samples > threshold && csr_has_canonical_format(n_row, Ap, Aj))
    {
        for(npy_int64 n = 0; n < n_samples; n++)
        {
            const npy_int64 i = Bi[n] < 0 ? Bi[n] + n_row : Bi[n]; // sample row
            const npy_int64 j = Bj[n] < 0 ? Bj[n] + n_col : Bj[n]; // sample column

            const I row_start = Ap[i];
            const I row_end   = Ap[i+1];

            if (row_start < row_end)
            {
                const I offset = static_cast<I>(std::lower_bound(Aj + row_start, Aj + row_end, j) - Aj);

                if (offset < row_end && Aj[offset] == j)
                    Bx[n] = Ax[offset];
                else
                    Bx[n] = 0;
            }
            else
            {
                Bx[n] = 0;
            }

        }
    }
    else
    {
        for(npy_int64 n = 0; n < n_samples; n++)
        {
            const npy_int64 i = Bi[n] < 0 ? Bi[n] + n_row : Bi[n]; // sample row
            const npy_int64 j = Bj[n] < 0 ? Bj[n] + n_col : Bj[n]; // sample column

            const I row_start = Ap[i];
            const I row_end   = Ap[i+1];

            T x = 0;

            for(I jj = row_start; jj < row_end; jj++)
            {
                if (Aj[jj] == j)
                    x += Ax[jj];
            }

            Bx[n] = x;
        }

    }
}

/*
 * Determine the data offset at specific locations
 *
 * Input Arguments:
 *   npy_int64 n_row     - number of rows in A
 *   npy_int64 n_col     - number of columns in A
 *   I  Ap[n_row+1]      - row pointer
 *   I  Aj[nnz(A)]       - column indices
 *   npy_int64 n_samples - number of samples
 *   I  Bi[N]            - sample rows
 *   I  Bj[N]            - sample columns
 *
 * Output Arguments:
 *   I  Bp[N]            - offsets into Aj; -1 if non-existent
 *
 * Return value:
 *   1 if any sought entries are duplicated, in which case the
 *   function has exited early; 0 otherwise.
 *
 * Note:
 *   Output array Bp must be preallocated
 *
 *   Complexity: varies. See csr_sample_values
 *
 */
template <class I>
int csr_sample_offsets(const npy_int64 n_row,
                       const npy_int64 n_col,
                       const I Ap[],
                       const I Aj[],
                       const npy_int64 n_samples,
                       const I Bi[],
                       const I Bj[],
                             I Bp[])
{
    const I nnz = Ap[n_row];
    const I threshold = nnz / 10; // constant is arbitrary

    if (n_samples > threshold && csr_has_canonical_format(n_row, Ap, Aj))
    {
        for(npy_int64 n = 0; n < n_samples; n++)
        {
            const npy_int64 i = Bi[n] < 0 ? Bi[n] + n_row : Bi[n]; // sample row
            const npy_int64 j = Bj[n] < 0 ? Bj[n] + n_col : Bj[n]; // sample column

            const I row_start = Ap[i];
            const I row_end   = Ap[i+1];

            if (row_start < row_end)
            {
                const I offset = static_cast<I>(std::lower_bound(Aj + row_start, Aj + row_end, j) - Aj);

                if (offset < row_end && Aj[offset] == j)
                    Bp[n] = offset;
                else
                    Bp[n] = -1;
            }
            else
            {
                Bp[n] = -1;
            }
        }
    }
    else
    {
        for(npy_int64 n = 0; n < n_samples; n++)
        {
            const npy_int64 i = Bi[n] < 0 ? Bi[n] + n_row : Bi[n]; // sample row
            const npy_int64 j = Bj[n] < 0 ? Bj[n] + n_col : Bj[n]; // sample column

            const I row_start = Ap[i];
            const I row_end   = Ap[i+1];

            I offset = -1;

            for(I jj = row_start; jj < row_end; jj++)
            {
                if (Aj[jj] == j) {
                    offset = jj;
                    for (jj++; jj < row_end; jj++) {
                        if (Aj[jj] == j) {
                            offset = -2;
                            return 1;
                        }
                    }
                }
            }
            Bp[n] = offset;
        }
    }
    return 0;
}

/*
 * Stack CSR matrices in A horizontally (column wise)
 *
 * Input Arguments:
 *   npy_int64 n_blocks               - number of matrices in A
 *   npy_int64 n_row                  - number of rows in any matrix in A
 *   I  n_col_cat[n_blocks]           - number of columns in each matrix in A concatenated
 *   I  Ap_cat[n_blocks*(n_row + 1)]  - row indices of each matrix in A concatenated
 *   I  Aj_cat[nnz(A)]                - column indices of each matrix in A concatenated
 *   T  Ax_cat[nnz(A)]                - nonzeros of each matrix in A concatenated
 *
 * Output Arguments:
 *   I Bp  - row pointer
 *   I Bj  - column indices
 *   T Bx  - nonzeros
 *
 * Note:
 *   All output arrays Bp, Bj, Bx must be preallocated
 *
 *   Complexity: Linear.  Specifically O(nnz(A) + n_blocks)
 *
 */
template <class I, class T>
void csr_hstack(const npy_int64 n_blocks,
                const npy_int64 n_row,
                const I n_col_cat[],
                const I Ap_cat[],
                const I Aj_cat[],
                const T Ax_cat[],
                      I Bp[],
                      I Bj[],
                      T Bx[])
{
    if (n_blocks == 0) {
        std::fill(Bp, Bp + n_row + 1, 0);
        return;
    }

    // First, mark the blocks in the input data while
    // computing their column offsets:
    std::vector<I> col_offset(n_blocks);
    std::vector<const I*> bAp(n_blocks);
    std::vector<const I*> bAj(n_blocks);
    std::vector<const T*> bAx(n_blocks);
    col_offset[0] = 0;
    bAp[0] = Ap_cat;
    bAj[0] = Aj_cat;
    bAx[0] = Ax_cat;
    for (npy_int64 b = 1; b < n_blocks; b++){
        col_offset[b] = col_offset[b - 1] + n_col_cat[b - 1];
        bAp[b] = bAp[b - 1] + (n_row + 1);
        bAj[b] = bAj[b - 1] + bAp[b - 1][n_row];
        bAx[b] = bAx[b - 1] + bAp[b - 1][n_row];
    }

    // Next, build the full output matrix:
    Bp[0] = 0;
    I s = 0;
    for(npy_int64 i = 0; i < n_row; i++){
        for (npy_int64 b = 0; b < n_blocks; b++){
            I jj_start = bAp[b][i];
            I jj_end = bAp[b][i + 1];
            I offset = col_offset[b];
            std::transform(&bAj[b][jj_start], &bAj[b][jj_end],
                           &Bj[s], [&](I x){return (x + offset);});
            std::copy(&bAx[b][jj_start], &bAx[b][jj_end], &Bx[s]);
            s += jj_end - jj_start;
        }
        Bp[i + 1] = s;
    }

}


/*
 * A test function checking the error handling
 */
inline int test_throw_error() {
    throw std::bad_alloc();
    return 1;
}

/* Declarations that only use the index type. */
#define SPTOOLS_CSR_EXTERN_INDEX_TEMPLATE(I) \
  extern template bool csr_has_canonical_format(const npy_int64 n_row, const I Ap[], const I Aj[]);

SPTOOLS_FOR_EACH_INDEX_TYPE(SPTOOLS_CSR_EXTERN_INDEX_TEMPLATE)
#undef SPTOOLS_CSR_EXTERN_INDEX_TEMPLATE

/* Declarations that use index and data types. */
#define SPTOOLS_CSR_EXTERN_TEMPLATE(I, T) \
  extern template void csr_sort_indices(const npy_int64 n_row, const I Ap[], I Aj[], T Ax[]); \
  extern template void csr_tocsc(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], I Bp[], I Bi[], T Bx[]); \
  extern template void csr_matmat(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], T Cx[]); \
  extern template void csr_binop_csr(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], npy_bool_wrapper Cx[], const std::not_equal_to<T>& op); \
  extern template void csr_binop_csr(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], npy_bool_wrapper Cx[], const std::less<T>& op); \
  extern template void csr_binop_csr(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], npy_bool_wrapper Cx[], const std::less_equal<T>& op); \
  extern template void csr_binop_csr(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], T Cx[], const std::multiplies<T>& op); \
  extern template void csr_binop_csr(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], T Cx[], const safe_divides<T>& op); \
  extern template void csr_binop_csr(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], T Cx[], const std::plus<T>& op); \
  extern template void csr_binop_csr(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], T Cx[], const std::minus<T>& op); \
  extern template void csr_binop_csr(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], T Cx[], const maximum<T>& op); \
  extern template void csr_binop_csr(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const I Bp[], const I Bj[], const T Bx[], I Cp[], I Cj[], T Cx[], const minimum<T>& op); \
  extern template void csr_matvec(const npy_int64 n_row, const npy_int64 n_col, const I Ap[], const I Aj[], const T Ax[], const T Xx[], T Yx[]); \
  extern template void csr_matvecs(const npy_int64 n_row, const npy_int64 n_col, const npy_int64 n_vecs, const I Ap[], const I Aj[], const T Ax[], const T Xx[], T Yx[]);

SPTOOLS_FOR_EACH_INDEX_DATA_TYPE_COMBINATION(SPTOOLS_CSR_EXTERN_TEMPLATE)
#undef SPTOOLS_CSR_EXTERN_TEMPLATE

#endif
