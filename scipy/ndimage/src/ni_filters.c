/* Copyright (C) 2003-2005 Peter J. Verveer
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 *
 * 1. Redistributions of source code must retain the above copyright
 *    notice, this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above
 *    copyright notice, this list of conditions and the following
 *    disclaimer in the documentation and/or other materials provided
 *    with the distribution.
 *
 * 3. The name of the author may not be used to endorse or promote
 *    products derived from this software without specific prior
 *    written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE AUTHOR ``AS IS'' AND ANY EXPRESS
 * OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR ANY
 * DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
 * GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
 * WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
 * NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

#include "ni_support.h"
#include "ni_filters.h"
#include <limits.h>
#include <math.h>

#define BUFFER_SIZE 256000

int NI_Correlate1D(PyArrayObject *input, PyArrayObject *weights,
                   int axis, PyArrayObject *output, NI_ExtendMode mode,
                   double cval, npy_intp origin)
{
    int symmetric = 0, more;
    npy_intp ii, jj, ll, lines, length, size1, size2, filter_size;
    double *ibuffer = NULL, *obuffer = NULL;
    npy_double *fw;
    NI_LineBuffer iline_buffer, oline_buffer;
    NPY_BEGIN_THREADS_DEF;

    /* test for symmetry or anti-symmetry: */
    filter_size = PyArray_SIZE(weights);
    size1 = filter_size / 2;
    size2 = filter_size - size1 - 1;
    fw = (void *)PyArray_DATA(weights);
    if (filter_size & 0x1) {
        symmetric = 1;
        for(ii = 1; ii <= filter_size / 2; ii++) {
            if (fabs(fw[ii + size1] - fw[size1 - ii]) > DBL_EPSILON) {
                symmetric = 0;
                break;
            }
        }
        if (symmetric == 0) {
            symmetric = -1;
            for(ii = 1; ii <= filter_size / 2; ii++) {
                if (fabs(fw[size1 + ii] + fw[size1 - ii]) > DBL_EPSILON) {
                    symmetric = 0;
                    break;
                }
            }
        }
    }
    /* allocate and initialize the line buffers: */
    lines = -1;
    if (!NI_AllocateLineBuffer(input, axis, size1 + origin, size2 - origin,
                                                         &lines, BUFFER_SIZE, &ibuffer))
        goto exit;
    if (!NI_AllocateLineBuffer(output, axis, 0, 0, &lines, BUFFER_SIZE,
                                                         &obuffer))
        goto exit;
    if (!NI_InitLineBuffer(input, axis, size1 + origin, size2 - origin,
                                                            lines, ibuffer, mode, cval, &iline_buffer))
        goto exit;
    if (!NI_InitLineBuffer(output, axis, 0, 0, lines, obuffer, mode, 0.0,
                                                 &oline_buffer))
        goto exit;

    NPY_BEGIN_THREADS;
    length = PyArray_NDIM(input) > 0 ? PyArray_DIM(input, axis) : 1;
    fw += size1;
    /* iterate over all the array lines: */
    do {
        /* copy lines from array to buffer: */
        if (!NI_ArrayToLineBuffer(&iline_buffer, &lines, &more)) {
            goto exit;
        }
        /* iterate over the lines in the buffers: */
        for(ii = 0; ii < lines; ii++) {
            /* get lines: */
            double *iline = NI_GET_LINE(iline_buffer, ii) + size1;
            double *oline = NI_GET_LINE(oline_buffer, ii);
            /* the correlation calculation: */
            if (symmetric > 0) {
                for(ll = 0; ll < length; ll++) {
                    oline[ll] = iline[0] * fw[0];
                    for(jj = -size1 ; jj < 0; jj++)
                        oline[ll] += (iline[jj] + iline[-jj]) * fw[jj];
                    ++iline;
                }
            } else if (symmetric < 0) {
                for(ll = 0; ll < length; ll++) {
                    oline[ll] = iline[0] * fw[0];
                    for(jj = -size1 ; jj < 0; jj++)
                        oline[ll] += (iline[jj] - iline[-jj]) * fw[jj];
                    ++iline;
                }
            } else {
                for(ll = 0; ll < length; ll++) {
                    oline[ll] = iline[size2] * fw[size2];
                    for(jj = -size1; jj < size2; jj++)
                        oline[ll] += iline[jj] * fw[jj];
                    ++iline;
                }
            }
        }
        /* copy lines from buffer to array: */
        if (!NI_LineBufferToArray(&oline_buffer)) {
            goto exit;
        }
    } while(more);
exit:
    NPY_END_THREADS;
    PyMem_RawFree(ibuffer);
    PyMem_RawFree(obuffer);
    return PyErr_Occurred() ? 0 : 1;
}

#define CASE_CORRELATE_POINT(_TYPE, _type, _pi, _weights, _offsets,        \
                             _filter_size, _cvalue, _res, _mv)             \
case _TYPE:                                                                \
{                                                                          \
    npy_intp _ii, _offset;                                                 \
    for (_ii = 0; _ii < _filter_size; ++_ii) {                             \
        _offset = _offsets[_ii];                                           \
        if (_offset == _mv) {                                              \
            _res += _weights[_ii] * _cvalue;                               \
        }                                                                  \
        else {                                                             \
            _res += _weights[_ii] * (double)(*((_type *)(_pi + _offset))); \
        }                                                                  \
    }                                                                      \
}                                                                          \
break

#define CASE_FILTER_OUT(_TYPE, _type, _po, _tmp) \
case _TYPE:                                      \
    *(_type *)_po = (_type)_tmp;                 \
    break

/* Avoid undefined behaviour of float -> unsigned conversions. */
#define CASE_FILTER_OUT_SAFE(_TYPE, _type, _po, _tmp)                  \
case _TYPE:                                                            \
    *(_type *)_po = (_tmp) > -1. ? (_type)(_tmp) : -(_type)(-_tmp);    \
    break

int NI_Correlate(PyArrayObject* input, PyArrayObject* weights,
                 PyArrayObject* output, NI_ExtendMode mode,
                 double cvalue, npy_intp *origins)
{
    npy_bool *pf = NULL;
    npy_intp fsize, jj, kk, filter_size = 0, border_flag_value;
    npy_intp *offsets = NULL, *oo, size;
    NI_FilterIterator fi;
    NI_Iterator ii, io;
    char *pi, *po;
    npy_double *pw;
    npy_double *ww = NULL;
    int err = 0;
    NPY_BEGIN_THREADS_DEF;

    /* get the footprint: */
    fsize = PyArray_SIZE(weights);
    pw = (npy_double*)PyArray_DATA(weights);
    pf = PyMem_RawMalloc(fsize * sizeof(npy_bool));
    if (!pf) {
        PyErr_NoMemory();
        goto exit;
    }
    for(jj = 0; jj < fsize; jj++) {
        if (fabs(pw[jj]) > DBL_EPSILON) {
            pf[jj] = 1;
            ++filter_size;
        } else {
            pf[jj] = 0;
        }
    }
    /* copy the weights to contiguous memory: */
    ww = PyMem_RawMalloc(filter_size * sizeof(npy_double));
    if (!ww) {
        PyErr_NoMemory();
        goto exit;
    }
    jj = 0;
    for(kk = 0; kk < fsize; kk++) {
        if (pf[kk]) {
            ww[jj++] = pw[kk];
        }
    }
    /* initialize filter offsets: */
    if (!NI_InitFilterOffsets(input, pf, PyArray_DIMS(weights), origins,
                              mode, &offsets, &border_flag_value, NULL)) {
        goto exit;
    }
    /* initialize filter iterator: */
    if (!NI_InitFilterIterator(PyArray_NDIM(input), PyArray_DIMS(weights),
                               filter_size, PyArray_DIMS(input), origins,
                               &fi)) {
        goto exit;
    }
    /* initialize input element iterator: */
    if (!NI_InitPointIterator(input, &ii))
        goto exit;
    /* initialize output element iterator: */
    if (!NI_InitPointIterator(output, &io))
        goto exit;

    NPY_BEGIN_THREADS;
    /* get data pointers an array size: */
    pi = (void *)PyArray_DATA(input);
    po = (void *)PyArray_DATA(output);
    size = PyArray_SIZE(input);
    /* iterator over the elements: */
    oo = offsets;
    for(jj = 0; jj < size; jj++) {
        double tmp = 0.0;
        switch (PyArray_TYPE(input)) {
            CASE_CORRELATE_POINT(NPY_BOOL, npy_bool,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_UBYTE, npy_ubyte,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_USHORT, npy_ushort,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_UINT, npy_uint,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_ULONG, npy_ulong,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_ULONGLONG, npy_ulonglong,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_BYTE, npy_byte,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_SHORT, npy_short,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_INT, npy_int,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_LONG, npy_long,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_LONGLONG, npy_longlong,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_FLOAT, npy_float,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            CASE_CORRELATE_POINT(NPY_DOUBLE, npy_double,
                                 pi, ww, oo, filter_size, cvalue, tmp,
                                 border_flag_value);
            default:
                err = 1;
                goto exit;
        }
        switch (PyArray_TYPE(output)) {
            CASE_FILTER_OUT_SAFE(NPY_BOOL, npy_bool, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_UBYTE, npy_ubyte, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_USHORT, npy_ushort, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_UINT, npy_uint, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_ULONG, npy_ulong, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_ULONGLONG, npy_ulonglong, po, tmp);
            CASE_FILTER_OUT(NPY_BYTE, npy_byte, po, tmp);
            CASE_FILTER_OUT(NPY_SHORT, npy_short, po, tmp);
            CASE_FILTER_OUT(NPY_INT, npy_int, po, tmp);
            CASE_FILTER_OUT(NPY_LONG, npy_long, po, tmp);
            CASE_FILTER_OUT(NPY_LONGLONG, npy_longlong, po, tmp);
            CASE_FILTER_OUT(NPY_FLOAT, npy_float, po, tmp);
            CASE_FILTER_OUT(NPY_DOUBLE, npy_double, po, tmp);
            default:
                err = 1;
                goto exit;
        }
        NI_FILTER_NEXT2(fi, ii, io, oo, pi, po);
    }
exit:
    NPY_END_THREADS;
    if (err == 1) {
        PyErr_SetString(PyExc_RuntimeError, "array type not supported");
    }
    PyMem_RawFree(offsets);
    PyMem_RawFree(ww);
    PyMem_RawFree(pf);
    return PyErr_Occurred() ? 0 : 1;
}

int
NI_UniformFilter1D(PyArrayObject *input, npy_intp filter_size,
                   int axis, PyArrayObject *output, NI_ExtendMode mode,
                   double cval, npy_intp origin)
{
    npy_intp lines, kk, ll, length, size1, size2;
    int more;
    double *ibuffer = NULL, *obuffer = NULL;
    NI_LineBuffer iline_buffer, oline_buffer;
    NPY_BEGIN_THREADS_DEF;

    size1 = filter_size / 2;
    size2 = filter_size - size1 - 1;
    /* allocate and initialize the line buffers: */
    lines = -1;
    if (!NI_AllocateLineBuffer(input, axis, size1 + origin, size2 - origin,
                                                         &lines, BUFFER_SIZE, &ibuffer))
        goto exit;
    if (!NI_AllocateLineBuffer(output, axis, 0, 0, &lines, BUFFER_SIZE,
                                                         &obuffer))
        goto exit;
    if (!NI_InitLineBuffer(input, axis, size1 + origin, size2 - origin,
                                                            lines, ibuffer, mode, cval, &iline_buffer))
        goto exit;
    if (!NI_InitLineBuffer(output, axis, 0, 0, lines, obuffer, mode, 0.0,
                                                 &oline_buffer))
        goto exit;
    NPY_BEGIN_THREADS;
    length = PyArray_NDIM(input) > 0 ? PyArray_DIM(input, axis) : 1;

    /* iterate over all the array lines: */
    do {
        /* copy lines from array to buffer: */
        if (!NI_ArrayToLineBuffer(&iline_buffer, &lines, &more)) {
            goto exit;
        }
        /* iterate over the lines in the buffers: */
        for(kk = 0; kk < lines; kk++) {
            /* get lines: */
            double *iline = NI_GET_LINE(iline_buffer, kk);
            double *oline = NI_GET_LINE(oline_buffer, kk);
            /* do the uniform filter: */
            double tmp = 0.0;
            double *l1 = iline;
            double *l2 = iline + filter_size;
            for (ll = 0; ll < filter_size; ++ll) {
                tmp += iline[ll];
            }
            oline[0] = tmp / filter_size;
            for (ll = 1; ll < length; ++ll) {
                tmp += *l2++ - *l1++;
                oline[ll] = tmp / filter_size;
            }
        }
        /* copy lines from buffer to array: */
        if (!NI_LineBufferToArray(&oline_buffer)) {
            goto exit;
        }
    } while(more);

 exit:
    NPY_END_THREADS;
    PyMem_RawFree(ibuffer);
    PyMem_RawFree(obuffer);
    return PyErr_Occurred() ? 0 : 1;
}

#define INCREASE_RING_PTR(ptr) \
    (ptr)++;                   \
    if ((ptr) >= end) {        \
        (ptr) = ring;          \
    }

#define DECREASE_RING_PTR(ptr) \
    if ((ptr) == ring) {       \
        (ptr) = end;           \
    }                          \
    (ptr)--;

int
NI_MinOrMaxFilter1D(PyArrayObject *input, npy_intp filter_size,
                    int axis, PyArrayObject *output, NI_ExtendMode mode,
                    double cval, npy_intp origin, int minimum)
{
    npy_intp lines, kk, ll, length, size1, size2;
    int more;
    double *ibuffer = NULL, *obuffer = NULL;
    NI_LineBuffer iline_buffer, oline_buffer;

    struct pairs {
        double value;
        npy_intp death;
    } *ring = NULL, *minpair, *end, *last;

    NPY_BEGIN_THREADS_DEF;

    size1 = filter_size / 2;
    size2 = filter_size - size1 - 1;
    /* allocate and initialize the line buffers: */
    lines = -1;
    if (!NI_AllocateLineBuffer(input, axis, size1 + origin, size2 - origin,
                                            &lines, BUFFER_SIZE, &ibuffer))
        goto exit;
    if (!NI_AllocateLineBuffer(output, axis, 0, 0, &lines, BUFFER_SIZE,
                                                                &obuffer))
        goto exit;
    if (!NI_InitLineBuffer(input, axis, size1 + origin, size2 - origin,
                                lines, ibuffer, mode, cval, &iline_buffer))
        goto exit;
    if (!NI_InitLineBuffer(output, axis, 0, 0, lines, obuffer, mode, 0.0,
                                                            &oline_buffer))
        goto exit;

    NPY_BEGIN_THREADS;
    length = PyArray_NDIM(input) > 0 ? PyArray_DIM(input, axis) : 1;

    /* ring is a dequeue of pairs implemented as a circular array */
    ring = PyMem_RawMalloc(filter_size * sizeof(struct pairs));
    if (!ring) {
        goto exit;
    }
    end = ring + filter_size;

    /* iterate over all the array lines: */
    do {
        /* copy lines from array to buffer: */
        if (!NI_ArrayToLineBuffer(&iline_buffer, &lines, &more)) {
            goto exit;
        }
        /* iterate over the lines in the buffers: */
        for(kk = 0; kk < lines; kk++) {
            /* get lines: */
            double *iline = NI_GET_LINE(iline_buffer, kk);
            double *oline = NI_GET_LINE(oline_buffer, kk);

            /* This check could be moved out to the Python wrapper */
            if (filter_size == 1) {
                memcpy(oline, iline, sizeof(double) * length);
            }
            else {
                /*
                 * Original code by Richard Harter, adapted from:
                 * http://www.richardhartersworld.com/cri/2001/slidingmin.html
                 */
                minpair = ring;
                minpair->value = *iline++;
                minpair->death = filter_size;
                last = ring;

                for (ll = 1; ll < filter_size + length - 1; ll++) {
                    double val = *iline++;
                    if (minpair->death == ll) {
                        INCREASE_RING_PTR(minpair)
                    }
                    if ((minimum && val <= minpair->value) ||
                        (!minimum && val >= minpair->value)) {
                        minpair->value = val;
                        minpair->death = ll + filter_size;
                        last = minpair;
                    }
                    else {
                        while ((minimum && last->value >= val) ||
                               (!minimum && last->value <= val)) {
                            DECREASE_RING_PTR(last)
                        }
                        INCREASE_RING_PTR(last)
                        last->value = val;
                        last->death = ll + filter_size;
                    }
                    if (ll >= filter_size - 1) {
                        *oline++ = minpair->value;
                    }
                }
            }
        }
        /* copy lines from buffer to array: */
        if (!NI_LineBufferToArray(&oline_buffer)) {
            goto exit;
        }
    } while(more);

 exit:
    NPY_END_THREADS;
    PyMem_RawFree(ibuffer);
    PyMem_RawFree(obuffer);
    PyMem_RawFree(ring);
    return PyErr_Occurred() ? 0 : 1;
}

#undef DECREASE_RING_PTR
#undef INCREASE_RING_PTR


#define CASE_MIN_OR_MAX_POINT(_TYPE, _type, _pi, _offsets, _filter_size, \
                              _cval, _minimum, _res, _mv, _ss)           \
case _TYPE:                                                              \
{                                                                        \
    npy_intp _ii;                                                        \
    npy_intp _oo = _offsets[0];                                          \
    _type _tmp;                                                          \
    _type _cv = (_type)_cval;                                            \
    _res = _oo == _mv ? _cv : *(_type *)(_pi + _oo);                     \
    if (_ss != NULL) {                                                   \
        _res += _ss[0];                                                  \
    }                                                                    \
    for (_ii = 1; _ii < _filter_size; ++_ii) {                           \
        _oo = _offsets[_ii];                                             \
        _tmp = _oo == _mv ? _cv : *(_type *)(_pi + _oo);                 \
        if (_ss != NULL) {                                               \
            _tmp += (_type) _ss[_ii];                                    \
        }                                                                \
        if (_minimum) {                                                  \
            if (_tmp < _res) {                                           \
                _res = _tmp;                                             \
            }                                                            \
        }                                                                \
        else {                                                           \
            if (_tmp > _res) {                                           \
                _res = _tmp;                                             \
            }                                                            \
        }                                                                \
    }                                                                    \
}                                                                        \
break

int NI_MinOrMaxFilter(PyArrayObject* input, PyArrayObject* footprint,
                      PyArrayObject* structure, PyArrayObject* output,
                      NI_ExtendMode mode, double cvalue, npy_intp *origins,
                      int minimum)
{
    npy_bool *pf = NULL;
    npy_intp fsize, jj, kk, filter_size = 0, border_flag_value;
    npy_intp *offsets = NULL, *oo, size;
    NI_FilterIterator fi;
    NI_Iterator ii, io;
    char *pi, *po;
    int err = 0;
    double *ss = NULL;
    npy_double *ps;
    NPY_BEGIN_THREADS_DEF;

    /* get the footprint: */
    fsize = PyArray_SIZE(footprint);
    pf = (npy_bool*)PyArray_DATA(footprint);
    for(jj = 0; jj < fsize; jj++) {
        if (pf[jj]) {
            ++filter_size;
        }
    }
    /* get the structure: */
    if (structure) {
        ss = PyMem_RawMalloc(filter_size * sizeof(double));
        if (!ss) {
            PyErr_NoMemory();
            goto exit;
        }
        /* copy the weights to contiguous memory: */
        ps = (npy_double*)PyArray_DATA(structure);
        jj = 0;
        for(kk = 0; kk < fsize; kk++)
            if (pf[kk])
                ss[jj++] = minimum ? -ps[kk] : ps[kk];
    }
    /* initialize filter offsets: */
    if (!NI_InitFilterOffsets(input, pf, PyArray_DIMS(footprint), origins,
                              mode, &offsets, &border_flag_value, NULL)) {
        goto exit;
    }
    /* initialize filter iterator: */
    if (!NI_InitFilterIterator(PyArray_NDIM(input), PyArray_DIMS(footprint),
                               filter_size, PyArray_DIMS(input), origins,
                               &fi)) {
        goto exit;
    }
    /* initialize input element iterator: */
    if (!NI_InitPointIterator(input, &ii))
        goto exit;
    /* initialize output element iterator: */
    if (!NI_InitPointIterator(output, &io))
        goto exit;

    NPY_BEGIN_THREADS;

    /* get data pointers an array size: */
    pi = (void *)PyArray_DATA(input);
    po = (void *)PyArray_DATA(output);
    size = PyArray_SIZE(input);
    /* iterator over the elements: */
    oo = offsets;
    for(jj = 0; jj < size; jj++) {
        double tmp = 0.0;
        switch (PyArray_TYPE(input)) {
            CASE_MIN_OR_MAX_POINT(NPY_BOOL, npy_bool,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_UBYTE, npy_ubyte,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_USHORT, npy_ushort,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_UINT, npy_uint,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_ULONG, npy_ulong,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_ULONGLONG, npy_ulonglong,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_BYTE, npy_byte,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_SHORT, npy_short,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_INT, npy_int,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_LONG, npy_long,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_LONGLONG, npy_longlong,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_FLOAT, npy_float,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            CASE_MIN_OR_MAX_POINT(NPY_DOUBLE, npy_double,
                                  pi, oo, filter_size, cvalue, minimum, tmp,
                                  border_flag_value, ss);
            default:
                err = 1;
                goto exit;
        }
        switch (PyArray_TYPE(output)) {
            CASE_FILTER_OUT_SAFE(NPY_BOOL, npy_bool, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_UBYTE, npy_ubyte, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_USHORT, npy_ushort, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_UINT, npy_uint, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_ULONG, npy_ulong, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_ULONGLONG, npy_ulonglong, po, tmp);
            CASE_FILTER_OUT(NPY_BYTE, npy_byte, po, tmp);
            CASE_FILTER_OUT(NPY_SHORT, npy_short, po, tmp);
            CASE_FILTER_OUT(NPY_INT, npy_int, po, tmp);
            CASE_FILTER_OUT(NPY_LONG, npy_long, po, tmp);
            CASE_FILTER_OUT(NPY_LONGLONG, npy_longlong, po, tmp);
            CASE_FILTER_OUT(NPY_FLOAT, npy_float, po, tmp);
            CASE_FILTER_OUT(NPY_DOUBLE, npy_double, po, tmp);
            default:
                err = 1;
                goto exit;
        }
        NI_FILTER_NEXT2(fi, ii, io, oo, pi, po);
    }
exit:
    NPY_END_THREADS;
    if (err == 1) {
        PyErr_SetString(PyExc_RuntimeError, "array type not supported");
    }
    PyMem_RawFree(offsets);
    PyMem_RawFree(ss);
    return PyErr_Occurred() ? 0 : 1;
}

static double NI_Select(double *buffer, npy_intp min,
                        npy_intp max, npy_intp rank)
{
    npy_intp ii, jj;
    double x, t;

    if (min == max)
        return buffer[min];

    x = buffer[min];
    ii = min - 1;
    jj = max + 1;
    for(;;) {
        do
            jj--;
        while(buffer[jj] > x);
        do
            ii++;
        while(buffer[ii] < x);
        if (ii < jj) {
            t = buffer[ii];
            buffer[ii] = buffer[jj];
            buffer[jj] = t;
        } else {
            break;
        }
    }

    ii = jj - min + 1;
    if (rank < ii)
        return NI_Select(buffer, min, jj, rank);
    else
        return NI_Select(buffer, jj + 1, max, rank - ii);
}

#define CASE_RANK_POINT(_TYPE, _type, _pi, _offsets, _filter_size, \
                        _cval, _rank, _buffer, _res, _mv)          \
case _TYPE:                                                        \
{                                                                  \
    npy_intp _ii;                                                  \
    for (_ii = 0; _ii < _filter_size; ++_ii) {                     \
        npy_intp _offset = _offsets[_ii];                          \
        if (_offset == _mv) {                                      \
            _buffer[_ii] = (_type)_cval;                           \
        }                                                          \
        else {                                                     \
            _buffer[_ii] = *(_type *)(_pi + _offset);              \
        }                                                          \
    }                                                              \
    _res = (_type)NI_Select(_buffer, 0, _filter_size - 1, _rank);  \
}                                                                  \
break



#ifdef _MSC_VER
#define NI_MED_RESTRICT __restrict
#else
#define NI_MED_RESTRICT restrict
#endif

#define NI_MED_TILE 128

#define NI_MED_MIN(a, b) ((a) < (b) ? (a) : (b))
#define NI_MED_MAX(a, b) ((a) < (b) ? (b) : (a))

#define NI_MED_CE(type, a, b)            \
    do {                                 \
        type _lo = NI_MED_MIN((a), (b)); \
        type _hi = NI_MED_MAX((a), (b)); \
        (a) = _lo;                       \
        (b) = _hi;                       \
    } while (0)

#define NI_MED_SORT3(type, a, b, c) \
    do {                            \
        NI_MED_CE(type, a, c);      \
        NI_MED_CE(type, a, b);      \
        NI_MED_CE(type, b, c);      \
    } while (0)

#define NI_MED_MEDIAN3(type, a, b, c) \
    do {                              \
        NI_MED_CE(type, a, b);        \
        (b) = NI_MED_MIN((b), (c));   \
        (b) = NI_MED_MAX((a), (b));   \
    } while (0)

#define NI_MED_SORT5(type, a, b, c, d, e) \
    do {                                  \
        NI_MED_CE(type, a, d);            \
        NI_MED_CE(type, b, e);            \
        NI_MED_CE(type, a, c);            \
        NI_MED_CE(type, b, d);            \
        NI_MED_CE(type, a, b);            \
        NI_MED_CE(type, c, e);            \
        NI_MED_CE(type, b, c);            \
        NI_MED_CE(type, d, e);            \
        NI_MED_CE(type, c, d);            \
    } while (0)

#define NI_MED_SORT_COL5(type, col, c0, c1, c2, c3, c4) \
    do {                                                \
        (c0) = r0[col][i];                              \
        (c1) = r1[col][i];                              \
        (c2) = r2[col][i];                              \
        (c3) = r3[col][i];                              \
        (c4) = r4[col][i];                              \
        NI_MED_SORT5(type, c0, c1, c2, c3, c4);         \
    } while (0)

static inline npy_intp ni_med_extend_coord(npy_intp cc, npy_intp len,
                                           NI_ExtendMode mode)
{
    if (cc >= 0 && cc < len) {
        return cc;
    }
    switch (mode) {
        case NI_EXTEND_MIRROR:
            return (cc < 0) ? -cc : (2 * len - 2 - cc);
        case NI_EXTEND_REFLECT:
            return (cc < 0) ? (-cc - 1) : (2 * len - 1 - cc);
        case NI_EXTEND_WRAP:
        case NI_EXTEND_GRID_WRAP:
            return (cc < 0) ? (cc + len) : (cc - len);
        case NI_EXTEND_NEAREST:
            return (cc < 0) ? 0 : (len - 1);
        case NI_EXTEND_CONSTANT:
        case NI_EXTEND_GRID_CONSTANT:
        default:
            return -1;
    }
}

/* Sliding-window 2D median filters for 3x3 and 5x5 footprints.
 * Each row's horizontal K-pixel runs are sorted once into a K-row ring buffer
 * per L1-sized tile and reused across adjacent output rows. */
#define DEFINE_NI_MEDIAN2D_KERNELS(TAG, TYPE)                                  \
static void ni_median2d_border_##TAG(const TYPE *NI_MED_RESTRICT in,           \
                                     TYPE *NI_MED_RESTRICT out,                \
                                     npy_intp H, npy_intp W, int K,            \
                                     NI_ExtendMode mode, TYPE cval)            \
{                                                                              \
    const int rad = K / 2;                                                     \
    double bbuf[25];                                                           \
    for (npy_intp y = 0; y < H; y++) {                                         \
        int y_border = (y < rad || y >= H - rad);                              \
        for (npy_intp x = 0; x < W; x++) {                                     \
            if (!y_border && x == rad) {                                       \
                x = W - rad - 1;                                               \
                continue;                                                      \
            }                                                                  \
            int idx = 0;                                                       \
            for (int dy = -rad; dy <= rad; dy++) {                             \
                npy_intp yy = ni_med_extend_coord(y + dy, H, mode);            \
                for (int dx = -rad; dx <= rad; dx++) {                         \
                    npy_intp xx = ni_med_extend_coord(x + dx, W, mode);        \
                    bbuf[idx++] = (yy < 0 || xx < 0)                           \
                        ? (double)cval : (double)in[yy * W + xx];              \
                }                                                              \
            }                                                                  \
            out[y * W + x] = (TYPE)NI_Select(bbuf, 0, K * K - 1, K * K / 2);   \
        }                                                                      \
    }                                                                          \
}                                                                              \
static void ni_sort3_##TAG(const TYPE *NI_MED_RESTRICT src,                    \
                           TYPE dst[3][NI_MED_TILE], npy_intp w)               \
{                                                                              \
    for (npy_intp i = 0; i < w; i++) {                                         \
        TYPE a = src[i + 0];                                                   \
        TYPE b = src[i + 1];                                                   \
        TYPE c = src[i + 2];                                                   \
        NI_MED_SORT3(TYPE, a, b, c);                                           \
        dst[0][i] = a;                                                         \
        dst[1][i] = b;                                                         \
        dst[2][i] = c;                                                         \
    }                                                                          \
}                                                                              \
static void ni_median3_row_##TAG(const TYPE r0[3][NI_MED_TILE],                \
                                 const TYPE r1[3][NI_MED_TILE],                \
                                 const TYPE r2[3][NI_MED_TILE],                \
                                 TYPE *NI_MED_RESTRICT out, npy_intp w)        \
{                                                                              \
    for (npy_intp i = 0; i < w; i++) {                                         \
        TYPE a = NI_MED_MAX(NI_MED_MAX(r0[0][i], r1[0][i]), r2[0][i]);         \
        TYPE b0 = r0[1][i], b1 = r1[1][i], b2 = r2[1][i];                      \
        NI_MED_MEDIAN3(TYPE, b0, b1, b2);                                      \
        TYPE c = NI_MED_MIN(NI_MED_MIN(r0[2][i], r1[2][i]), r2[2][i]);         \
        NI_MED_MEDIAN3(TYPE, a, b1, c);                                        \
        out[i] = b1;                                                           \
    }                                                                          \
}                                                                              \
static void ni_median2d_3_##TAG(const TYPE *NI_MED_RESTRICT in,                \
                                TYPE *NI_MED_RESTRICT out,                     \
                                npy_intp H, npy_intp W,                        \
                                NI_ExtendMode mode, TYPE cval)                 \
{                                                                              \
    TYPE ring[3][3][NI_MED_TILE];                                              \
    const npy_intp x_inner = W - 2;                                            \
    const npy_intp y_inner = H - 2;                                            \
    for (npy_intp x0 = 0; x0 < x_inner; x0 += NI_MED_TILE) {                   \
        npy_intp w = x_inner - x0;                                             \
        if (w > NI_MED_TILE) {                                                 \
            w = NI_MED_TILE;                                                   \
        }                                                                      \
        ni_sort3_##TAG(in + x0, ring[0], w);                                   \
        ni_sort3_##TAG(in + W + x0, ring[1], w);                               \
        for (npy_intp y = 0; y < y_inner; y++) {                               \
            int cur = (int)((y + 2) % 3);                                      \
            ni_sort3_##TAG(in + (y + 2) * W + x0, ring[cur], w);               \
            ni_median3_row_##TAG(ring[y % 3], ring[(y + 1) % 3], ring[cur],    \
                                 out + (y + 1) * W + x0 + 1, w);               \
        }                                                                      \
    }                                                                          \
    ni_median2d_border_##TAG(in, out, H, W, 3, mode, cval);                    \
}                                                                              \
static void ni_sort5_##TAG(const TYPE *NI_MED_RESTRICT src,                    \
                           TYPE dst[5][NI_MED_TILE], npy_intp w)               \
{                                                                              \
    for (npy_intp i = 0; i < w; i++) {                                         \
        TYPE a = src[i + 0];                                                   \
        TYPE b = src[i + 1];                                                   \
        TYPE c = src[i + 2];                                                   \
        TYPE d = src[i + 3];                                                   \
        TYPE e = src[i + 4];                                                   \
        NI_MED_SORT5(TYPE, a, b, c, d, e);                                     \
        dst[0][i] = a;                                                         \
        dst[1][i] = b;                                                         \
        dst[2][i] = c;                                                         \
        dst[3][i] = d;                                                         \
        dst[4][i] = e;                                                         \
    }                                                                          \
}                                                                              \
static void ni_median5_row_##TAG(const TYPE r0[5][NI_MED_TILE],                \
                                 const TYPE r1[5][NI_MED_TILE],                \
                                 const TYPE r2[5][NI_MED_TILE],                \
                                 const TYPE r3[5][NI_MED_TILE],                \
                                 const TYPE r4[5][NI_MED_TILE],                \
                                 TYPE *NI_MED_RESTRICT out, npy_intp w)        \
{                                                                              \
    for (npy_intp i = 0; i < w; i++) {                                         \
        TYPE c0, c1, c2, c3, c4;                                               \
        NI_MED_SORT_COL5(TYPE, 0, c0, c1, c2, c3, c4);                         \
        TYPE a30 = c3, a40 = c4;                                               \
        NI_MED_SORT_COL5(TYPE, 1, c0, c1, c2, c3, c4);                         \
        TYPE a21 = c2, a31 = c3, a41 = c4;                                     \
        NI_MED_SORT_COL5(TYPE, 2, c0, c1, c2, c3, c4);                         \
        TYPE a12 = c1, a22 = c2, a32 = c3;                                     \
        NI_MED_SORT_COL5(TYPE, 3, c0, c1, c2, c3, c4);                         \
        TYPE a03 = c0, a13 = c1, a23 = c2;                                     \
        NI_MED_SORT_COL5(TYPE, 4, c0, c1, c2, c3, c4);                         \
        TYPE a04 = c0, a14 = c1;                                               \
        TYPE lo = NI_MED_MAX(NI_MED_MAX(a03, a12), NI_MED_MAX(a21, a30));      \
        TYPE hi = NI_MED_MIN(NI_MED_MIN(a14, a23), NI_MED_MIN(a32, a41));      \
        NI_MED_SORT5(TYPE, a04, a13, a22, a31, a40);                           \
        NI_MED_MEDIAN3(TYPE, lo, a22, hi);                                     \
        out[i] = a22;                                                          \
    }                                                                          \
}                                                                              \
static void ni_median2d_5_##TAG(const TYPE *NI_MED_RESTRICT in,                \
                                TYPE *NI_MED_RESTRICT out,                     \
                                npy_intp H, npy_intp W,                        \
                                NI_ExtendMode mode, TYPE cval)                 \
{                                                                              \
    TYPE ring[5][5][NI_MED_TILE];                                              \
    const npy_intp x_inner = W - 4;                                            \
    const npy_intp y_inner = H - 4;                                            \
    for (npy_intp x0 = 0; x0 < x_inner; x0 += NI_MED_TILE) {                   \
        npy_intp w = x_inner - x0;                                             \
        if (w > NI_MED_TILE) {                                                 \
            w = NI_MED_TILE;                                                   \
        }                                                                      \
        for (int r = 0; r < 4; r++) {                                          \
            ni_sort5_##TAG(in + r * W + x0, ring[r], w);                       \
        }                                                                      \
        for (npy_intp y = 0; y < y_inner; y++) {                               \
            int cur = (int)((y + 4) % 5);                                      \
            ni_sort5_##TAG(in + (y + 4) * W + x0, ring[cur], w);               \
            ni_median5_row_##TAG(ring[y % 5], ring[(y + 1) % 5],               \
                                 ring[(y + 2) % 5], ring[(y + 3) % 5],         \
                                 ring[cur], out + (y + 2) * W + x0 + 2, w);    \
        }                                                                      \
    }                                                                          \
    ni_median2d_border_##TAG(in, out, H, W, 5, mode, cval);                    \
}

DEFINE_NI_MEDIAN2D_KERNELS(u8, npy_ubyte)
DEFINE_NI_MEDIAN2D_KERNELS(u16, npy_ushort)
DEFINE_NI_MEDIAN2D_KERNELS(i32, npy_int)
DEFINE_NI_MEDIAN2D_KERNELS(f32, npy_float)
DEFINE_NI_MEDIAN2D_KERNELS(f64, npy_double)

static int ni_try_fast_median(PyArrayObject *input, int rank,
                              PyArrayObject *footprint, npy_intp filter_size,
                              PyArrayObject *output, NI_ExtendMode mode,
                              double cvalue, npy_intp *origins)
{
    if (PyArray_NDIM(input) != 2 ||
        PyArray_TYPE(input) != PyArray_TYPE(output) ||
        !PyArray_ISBEHAVED_RO(input) || !PyArray_ISBEHAVED(output)) {
        return 0;
    }
    const char *in_start = (const char *)PyArray_DATA(input);
    const char *in_end = in_start + PyArray_NBYTES(input);
    const char *out_start = (const char *)PyArray_DATA(output);
    const char *out_end = out_start + PyArray_NBYTES(output);
    if (in_start < out_end && out_start < in_end) {
        return 0;
    }
    if (filter_size != PyArray_SIZE(footprint) || rank != filter_size / 2 ||
        origins[0] != 0 || origins[1] != 0) {
        return 0;
    }
    if (mode != NI_EXTEND_MIRROR && mode != NI_EXTEND_REFLECT &&
        mode != NI_EXTEND_WRAP && mode != NI_EXTEND_GRID_WRAP &&
        mode != NI_EXTEND_NEAREST && mode != NI_EXTEND_CONSTANT &&
        mode != NI_EXTEND_GRID_CONSTANT) {
        return 0;
    }
    npy_intp *fdims = PyArray_DIMS(footprint);
    npy_intp *idims = PyArray_DIMS(input);
    npy_intp K = fdims[0];
    if (fdims[1] != K || (K != 3 && K != 5) || idims[0] <= K || idims[1] <= K) {
        return 0;
    }
    int dtype = PyArray_TYPE(input);
    if (dtype != NPY_UBYTE && dtype != NPY_USHORT && dtype != NPY_INT &&
        dtype != NPY_FLOAT && dtype != NPY_DOUBLE) {
        return 0;
    }
    if (mode == NI_EXTEND_CONSTANT || mode == NI_EXTEND_GRID_CONSTANT) {
        if ((dtype == NPY_UBYTE && (isnan(cvalue) || cvalue < 0.0 || cvalue > 255.0)) ||
            (dtype == NPY_USHORT && (isnan(cvalue) || cvalue < 0.0 || cvalue > 65535.0)) ||
            (dtype == NPY_INT && (isnan(cvalue) || cvalue < (double)INT_MIN || cvalue > (double)INT_MAX))) {
            return 0;
        }
    }

    NPY_BEGIN_THREADS_DEF;
    NPY_BEGIN_THREADS;
#define CASE_FAST_MEDIAN(NPY_T, C_T, TAG)                                      \
    case NPY_T:                                                                \
        if (K == 3) {                                                          \
            ni_median2d_3_##TAG((const C_T *)PyArray_DATA(input),              \
                                (C_T *)PyArray_DATA(output), idims[0],         \
                                idims[1], mode, (C_T)cvalue);                  \
        } else {                                                               \
            ni_median2d_5_##TAG((const C_T *)PyArray_DATA(input),              \
                                (C_T *)PyArray_DATA(output), idims[0],         \
                                idims[1], mode, (C_T)cvalue);                  \
        }                                                                      \
        break
    switch (dtype) {
        CASE_FAST_MEDIAN(NPY_UBYTE, npy_ubyte, u8);
        CASE_FAST_MEDIAN(NPY_USHORT, npy_ushort, u16);
        CASE_FAST_MEDIAN(NPY_INT, npy_int, i32);
        CASE_FAST_MEDIAN(NPY_FLOAT, npy_float, f32);
        CASE_FAST_MEDIAN(NPY_DOUBLE, npy_double, f64);
    }
#undef CASE_FAST_MEDIAN
    NPY_END_THREADS;
    return 1;
}

int NI_RankFilter(PyArrayObject* input, int rank,
                  PyArrayObject* footprint, PyArrayObject* output,
                  NI_ExtendMode mode, double cvalue, npy_intp *origins)
{
    npy_intp fsize, jj, filter_size = 0, border_flag_value;
    npy_intp *offsets = NULL, *oo, size;
    NI_FilterIterator fi;
    NI_Iterator ii, io;
    char *pi, *po;
    npy_bool *pf = NULL;
    double *buffer = NULL;
    int err = 0;
    NPY_BEGIN_THREADS_DEF;

    /* get the footprint: */
    fsize = PyArray_SIZE(footprint);
    pf = (npy_bool*)PyArray_DATA(footprint);
    for(jj = 0; jj < fsize; jj++) {
        if (pf[jj]) {
            ++filter_size;
        }
    }
    if (ni_try_fast_median(input, rank, footprint, filter_size, output, mode,
                           cvalue, origins)) {
        return 1;
    }
    /* buffer for rank calculation: */
    buffer = PyMem_RawMalloc(filter_size * sizeof(double));
    if (!buffer) {
        PyErr_NoMemory();
        goto exit;
    }
    /* iterator over the elements: */
    oo = offsets;
    /* initialize filter offsets: */
    if (!NI_InitFilterOffsets(input, pf, PyArray_DIMS(footprint), origins,
                              mode, &offsets, &border_flag_value, NULL)) {
        goto exit;
    }
    /* initialize filter iterator: */
    if (!NI_InitFilterIterator(PyArray_NDIM(input), PyArray_DIMS(footprint),
                               filter_size, PyArray_DIMS(input), origins,
                               &fi)) {
        goto exit;
    }
    /* initialize input element iterator: */
    if (!NI_InitPointIterator(input, &ii))
        goto exit;
    /* initialize output element iterator: */
    if (!NI_InitPointIterator(output, &io))
        goto exit;

    NPY_BEGIN_THREADS;
    /* get data pointers an array size: */
    pi = (void *)PyArray_DATA(input);
    po = (void *)PyArray_DATA(output);
    size = PyArray_SIZE(input);
    /* iterator over the elements: */
    oo = offsets;
    for(jj = 0; jj < size; jj++) {
        double tmp = 0.0;
        switch (PyArray_TYPE(input)) {
            CASE_RANK_POINT(NPY_BOOL, npy_bool,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_UBYTE, npy_ubyte,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_USHORT, npy_ushort,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_UINT, npy_uint,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_ULONG, npy_ulong,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_ULONGLONG, npy_ulonglong,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_BYTE, npy_byte,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_SHORT, npy_short,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_INT, npy_int,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_LONG, npy_long,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_LONGLONG, npy_longlong,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_FLOAT, npy_float,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            CASE_RANK_POINT(NPY_DOUBLE, npy_double,
                            pi, oo, filter_size, cvalue, rank, buffer, tmp,
                            border_flag_value);
            default:
                err = 1;
                goto exit;
        }
        switch (PyArray_TYPE(output)) {
            CASE_FILTER_OUT_SAFE(NPY_BOOL, npy_bool, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_UBYTE, npy_ubyte, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_USHORT, npy_ushort, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_UINT, npy_uint, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_ULONG, npy_ulong, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_ULONGLONG, npy_ulonglong, po, tmp);
            CASE_FILTER_OUT(NPY_BYTE, npy_byte, po, tmp);
            CASE_FILTER_OUT(NPY_SHORT, npy_short, po, tmp);
            CASE_FILTER_OUT(NPY_INT, npy_int, po, tmp);
            CASE_FILTER_OUT(NPY_LONG, npy_long, po, tmp);
            CASE_FILTER_OUT(NPY_LONGLONG, npy_longlong, po, tmp);
            CASE_FILTER_OUT(NPY_FLOAT, npy_float, po, tmp);
            CASE_FILTER_OUT(NPY_DOUBLE, npy_double, po, tmp);
            default:
                err = 1;
                goto exit;
        }
        NI_FILTER_NEXT2(fi, ii, io, oo, pi, po);
    }
exit:
    NPY_END_THREADS;
    if (err == 1) {
        PyErr_SetString(PyExc_RuntimeError, "array type not supported");
    }
    PyMem_RawFree(offsets);
    PyMem_RawFree(buffer);
    return PyErr_Occurred() ? 0 : 1;
}

int NI_GenericFilter1D(PyArrayObject *input,
            int (*function)(double*, npy_intp, double*, npy_intp, void*),
            void* data, npy_intp filter_size, int axis, PyArrayObject *output,
            NI_ExtendMode mode, double cval, npy_intp origin)
{
    int more;
    npy_intp ii, lines, length, size1, size2;
    double *ibuffer = NULL, *obuffer = NULL;
    NI_LineBuffer iline_buffer, oline_buffer;

    /* allocate and initialize the line buffers: */
    size1 = filter_size / 2;
    size2 = filter_size - size1 - 1;
    lines = -1;
    if (!NI_AllocateLineBuffer(input, axis, size1 + origin, size2 - origin,
                                                         &lines, BUFFER_SIZE, &ibuffer))
        goto exit;
    if (!NI_AllocateLineBuffer(output, axis, 0, 0, &lines, BUFFER_SIZE,
                                                         &obuffer))
        goto exit;
    if (!NI_InitLineBuffer(input, axis, size1 + origin, size2 - origin,
                                                            lines, ibuffer, mode, cval, &iline_buffer))
        goto exit;
    if (!NI_InitLineBuffer(output, axis, 0, 0, lines, obuffer, mode, 0.0,
                                                 &oline_buffer))
        goto exit;
    length = PyArray_NDIM(input) > 0 ? PyArray_DIM(input, axis) : 1;
    /* iterate over all the array lines: */
    do {
        /* copy lines from array to buffer: */
        if (!NI_ArrayToLineBuffer(&iline_buffer, &lines, &more)) {
            goto exit;
        }
        /* iterate over the lines in the buffers: */
        for(ii = 0; ii < lines; ii++) {
            /* get lines: */
            double *iline = NI_GET_LINE(iline_buffer, ii);
            double *oline = NI_GET_LINE(oline_buffer, ii);
            if (!function(iline, length + size1 + size2, oline, length, data)) {
                if (!PyErr_Occurred()) {
                    PyErr_SetString(PyExc_RuntimeError,
                                "unknown error in line processing function");
                }
                goto exit;
            }
        }
        /* copy lines from buffer to array: */
        if (!NI_LineBufferToArray(&oline_buffer)) {
            goto exit;
        }
    } while(more);
exit:
    PyMem_RawFree(ibuffer);
    PyMem_RawFree(obuffer);
    return PyErr_Occurred() ? 0 : 1;
}


#define CASE_FILTER_POINT(_TYPE, _type, _pi, _offsets, _filter_size, _cvalue, \
                          _res, _mv, _function, _data, _buffer)               \
case _TYPE:                                                                   \
{                                                                             \
    npy_intp _ii;                                                             \
    for (_ii = 0; _ii < _filter_size; ++_ii) {                                \
        const npy_intp _offset = _offsets[_ii];                               \
        if (_offset == _mv) {                                                 \
            _buffer[_ii] = (double)_cvalue;                                   \
        }                                                                     \
        else {                                                                \
            _buffer[_ii] = (double)(*(_type*)(_pi + _offset));                \
        }                                                                     \
    }                                                                         \
    if (!_function(_buffer, _filter_size, &_res, _data)) {                    \
        if (!PyErr_Occurred()) {                                              \
            PyErr_SetString(PyExc_RuntimeError,                               \
                            "unknown error in filter function");              \
            goto exit;                                                        \
        }                                                                     \
    }                                                                         \
}                                                                             \
break

int NI_GenericFilter(PyArrayObject* input,
            int (*function)(double*, npy_intp, double*, void*), void *data,
            PyArrayObject* footprint, PyArrayObject* output,
            NI_ExtendMode mode, double cvalue, npy_intp *origins)
{
    npy_bool *pf = NULL;
    npy_intp fsize, jj, filter_size = 0, border_flag_value;
    npy_intp *offsets = NULL, *oo, size;
    NI_FilterIterator fi;
    NI_Iterator ii, io;
    char *pi, *po;
    double *buffer = NULL;

    /* get the footprint: */
    fsize = PyArray_SIZE(footprint);
    pf = (npy_bool*)PyArray_DATA(footprint);
    for(jj = 0; jj < fsize; jj++) {
        if (pf[jj])
            ++filter_size;
    }
    /* initialize filter offsets: */
    if (!NI_InitFilterOffsets(input, pf, PyArray_DIMS(footprint), origins,
                              mode, &offsets, &border_flag_value, NULL)) {
        goto exit;
    }
    /* initialize filter iterator: */
    if (!NI_InitFilterIterator(PyArray_NDIM(input), PyArray_DIMS(footprint),
                               filter_size, PyArray_DIMS(input), origins,
                               &fi)) {
        goto exit;
    }
    /* initialize input element iterator: */
    if (!NI_InitPointIterator(input, &ii))
        goto exit;
    /* initialize output element iterator: */
    if (!NI_InitPointIterator(output, &io))
        goto exit;
    /* get data pointers an array size: */
    pi = (void *)PyArray_DATA(input);
    po = (void *)PyArray_DATA(output);
    size = PyArray_SIZE(input);
    /* buffer for filter calculation: */
    buffer = PyMem_RawMalloc(filter_size * sizeof(double));
    if (!buffer) {
        PyErr_NoMemory();
        goto exit;
    }
    /* iterate over the elements: */
    oo = offsets;
    for(jj = 0; jj < size; jj++) {
        double tmp = 0.0;
        switch (PyArray_TYPE(input)) {
            CASE_FILTER_POINT(NPY_BOOL, npy_bool,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_UBYTE, npy_ubyte,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_USHORT, npy_ushort,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_UINT, npy_uint,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_ULONG, npy_ulong,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_ULONGLONG, npy_ulonglong,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_BYTE, npy_byte,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_SHORT, npy_short,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_INT, npy_int,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_LONG, npy_long,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_LONGLONG, npy_longlong,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_FLOAT, npy_float,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            CASE_FILTER_POINT(NPY_DOUBLE, npy_double,
                              pi, oo, filter_size, cvalue, tmp,
                              border_flag_value, function, data, buffer);
            default:
                PyErr_SetString(PyExc_RuntimeError,
                                "array type not supported");
                goto exit;
        }
        switch (PyArray_TYPE(output)) {
            CASE_FILTER_OUT_SAFE(NPY_BOOL, npy_bool, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_UBYTE, npy_ubyte, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_USHORT, npy_ushort, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_UINT, npy_uint, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_ULONG, npy_ulong, po, tmp);
            CASE_FILTER_OUT_SAFE(NPY_ULONGLONG, npy_ulonglong, po, tmp);
            CASE_FILTER_OUT(NPY_BYTE, npy_byte, po, tmp);
            CASE_FILTER_OUT(NPY_SHORT, npy_short, po, tmp);
            CASE_FILTER_OUT(NPY_INT, npy_int, po, tmp);
            CASE_FILTER_OUT(NPY_LONG, npy_long, po, tmp);
            CASE_FILTER_OUT(NPY_LONGLONG, npy_longlong, po, tmp);
            CASE_FILTER_OUT(NPY_FLOAT, npy_float, po, tmp);
            CASE_FILTER_OUT(NPY_DOUBLE, npy_double, po, tmp);
            default:
                PyErr_SetString(PyExc_RuntimeError,
                                "array type not supported");
                goto exit;
        }
        NI_FILTER_NEXT2(fi, ii, io, oo, pi, po);
    }
exit:
    PyMem_RawFree(offsets);
    PyMem_RawFree(buffer);
    return PyErr_Occurred() ? 0 : 1;
}
