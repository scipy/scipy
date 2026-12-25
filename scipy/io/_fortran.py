"""
Module to read / write Fortran unformatted sequential files.

This is in the spirit of code written by Neil Martinsen-Burrell and Joe Zuntz.

"""
import warnings
import numpy as np

from scipy._lib._array_api import xp_capabilities

__all__ = ['FortranFile', 'FortranEOFError', 'FortranFormattingError']


class FortranEOFError(TypeError, OSError):
    """Indicates that the file ended properly.

    This error descends from TypeError because the code used to raise
    TypeError (and this was the only way to know that the file had
    ended) so users might have ``except TypeError:``.

    """
    pass


class FortranFormattingError(TypeError, OSError):
    """Indicates that the file ended mid-record.

    Descends from TypeError for backward compatibility.

    """
    pass


@xp_capabilities(out_of_scope=True)
class FortranFile:
    """
    A file object for unformatted sequential files from Fortran code.

    Parameters
    ----------
    filename : file or str
        Open file object or filename.
    mode : {'r', 'w'}, optional
        Read-write mode, default is 'r'.
    header_dtype : dtype, optional
        Data type of the header. Size and endianness must match the input/output file.

    Notes
    -----
    These files are broken up into records of unspecified types. The size of
    each record is given at the start (although the size of this header is not
    standard) and the data is written onto disk without any formatting. Fortran
    compilers supporting the BACKSPACE statement will write a second copy of
    the size to facilitate backwards seeking.

    This class only supports files written with both sizes for the record.
    Reading subrecords used in Intel and gfortran compilers for records greater
    than 2GB with a 4-byte header is supported by `read_record`; `write_record`
    writes single records only.

    An example of an unformatted sequential file in Fortran would be written as::

        OPEN(1, FILE=myfilename, FORM='unformatted')

        WRITE(1) myvariable

    Since this is a non-standard file format, whose contents depend on the
    compiler and the endianness of the machine, caution is advised. Files from
    gfortran 4.8.0 and gfortran 4.1.2 on x86_64 are known to work.

    Consider using Fortran direct-access files or files from the newer Stream
    I/O, which can be easily read by `numpy.fromfile`.

    Examples
    --------
    To create an unformatted sequential Fortran file:

    >>> from scipy.io import FortranFile
    >>> import numpy as np
    >>> f = FortranFile('test.unf', 'w')
    >>> f.write_record(np.array([1,2,3,4,5], dtype=np.int32))
    >>> f.write_record(np.linspace(0,1,20).reshape((5,4)).T)
    >>> f.close()

    To read this file:

    >>> f = FortranFile('test.unf', 'r')
    >>> print(f.read_ints(np.int32))
    [1 2 3 4 5]
    >>> print(f.read_reals(float).reshape((5,4), order="F"))
    [[0.         0.05263158 0.10526316 0.15789474]
     [0.21052632 0.26315789 0.31578947 0.36842105]
     [0.42105263 0.47368421 0.52631579 0.57894737]
     [0.63157895 0.68421053 0.73684211 0.78947368]
     [0.84210526 0.89473684 0.94736842 1.        ]]
    >>> f.close()

    Or, in Fortran::

        integer :: a(5), i
        double precision :: b(5,4)
        open(1, file='test.unf', form='unformatted')
        read(1) a
        read(1) b
        close(1)
        write(*,*) a
        do i = 1, 5
            write(*,*) b(i,:)
        end do

    """
    def __init__(self, filename, mode='r', header_dtype=np.uint32):
        if header_dtype is None:
            raise ValueError('Must specify dtype')

        header_dtype = np.dtype(header_dtype)
        if header_dtype.kind != 'u':
            warnings.warn("Given a dtype which is not unsigned.", stacklevel=2)

        if mode not in 'rw' or len(mode) != 1:
            raise ValueError('mode must be either r or w')

        if hasattr(filename, 'seek'):
            self._fp = filename
        else:
            self._fp = open(filename, f'{mode}b')

        self._header_dtype = header_dtype

    def _read_size(self, eof_ok=False):
        n = self._header_dtype.itemsize
        b = self._fp.read(n)
        if (not b) and eof_ok:
            raise FortranEOFError("End of file occurred at end of record")
        elif len(b) < n:
            raise FortranFormattingError(
                "End of file in the middle of the record size")
        return int(np.frombuffer(b, dtype=self._header_dtype, count=1)[0])

    def _read_signed_size(self, eof_ok=False):
        size = self._read_size(eof_ok=eof_ok)
        if self._header_dtype.kind == 'u':
            sign_bit = 1 << (8 * self._header_dtype.itemsize - 1)
            if size >= sign_bit:
                size -= sign_bit << 1
        return size

    def _read_exact_into(self, mv):
        total = len(mv)
        pos = 0
        if hasattr(self._fp, 'readinto'):
            while pos < total:
                n = self._fp.readinto(mv[pos:])
                if not n:
                    raise FortranFormattingError(
                        "End of file in the middle of a record")
                pos += n
        else:
            while pos < total:
                chunk = self._fp.read(total - pos)
                if not chunk:
                    raise FortranFormattingError(
                        "End of file in the middle of a record")
                mv[pos:pos + len(chunk)] = chunk
                pos += len(chunk)

    def _read_subrecords(self, first_size, dtypes, block_size):
        # gfortran / Intel subrecord convention:
        # - Leading marker < 0 indicates another subrecord follows.
        # - Trailing marker < 0 indicates a preceding subrecord exists.
        # - abs(marker) is the payload size in bytes for that subrecord.
        subrecords = []
        total_size = 0
        marker = first_size
        has_prev = False

        while True:
            has_next = marker < 0
            payload_size = -marker if has_next else marker
            data_offset = self._fp.tell()
            self._fp.seek(payload_size, 1)

            trailing = self._read_signed_size()
            expected_trailing = -payload_size if has_prev else payload_size
            if trailing != expected_trailing:
                raise ValueError(
                    'Sizes do not agree in the header and footer for '
                    'this record - check header dtype'
                )

            subrecords.append((data_offset, payload_size))
            total_size += payload_size

            if not has_next:
                break
            has_prev = True
            marker = self._read_signed_size()

        end_offset = self._fp.tell()

        num_blocks, remainder = divmod(total_size, block_size)
        if remainder != 0:
            raise ValueError(
                f'Size obtained ({total_size}) is not a multiple of the '
                f'dtypes given ({block_size}).'
            )

        if len(dtypes) != 1 and total_size != block_size:
            raise ValueError(
                f'Size obtained ({total_size}) does not match with the '
                f'expected size ({block_size}) of multi-item record'
            )

        data = [np.empty(num_blocks, dtype=dt) for dt in dtypes]
        sub_idx = 0
        sub_offset, sub_rem = subrecords[0]
        if sub_rem > 0:
            self._fp.seek(sub_offset)

        for r in data:
            nbytes = r.nbytes
            if nbytes == 0:
                continue
            mv = memoryview(r).cast('B')
            dst_pos = 0
            while dst_pos < nbytes:
                while sub_rem == 0:
                    sub_idx += 1
                    sub_offset, sub_rem = subrecords[sub_idx]
                    if sub_rem > 0:
                        self._fp.seek(sub_offset)
                chunk_len = min(nbytes - dst_pos, sub_rem)
                self._read_exact_into(mv[dst_pos:dst_pos + chunk_len])
                dst_pos += chunk_len
                sub_rem -= chunk_len

        self._fp.seek(end_offset)

        result = []
        for r, dt in zip(data, dtypes):
            if dt.shape != () and num_blocks == 1:
                assert r.shape == (1,) + dt.shape
                r = r[0]
            result.append(r)

        if len(dtypes) == 1:
            return result[0]
        else:
            return tuple(result)

    def write_record(self, *items):
        """
        Write a record (including sizes) to the file.

        Parameters
        ----------
        *items : array_like
            The data arrays to write.

        Notes
        -----
        Writes data items to a file::

            write_record(a.T, b.T, c.T, ...)

            write(1) a, b, c, ...

        Note that data in multidimensional arrays is written in
        row-major order --- to make them read correctly by Fortran
        programs, you need to transpose the arrays yourself when
        writing them.

        """
        items = tuple(np.asarray(item) for item in items)
        total_size = sum(item.nbytes for item in items)

        nb = np.array([total_size], dtype=self._header_dtype)

        nb.tofile(self._fp)
        for item in items:
            item.tofile(self._fp)
        nb.tofile(self._fp)

    def read_record(self, *dtypes, dtype=None):
        """
        Reads a record of a given type from the file.

        Parameters
        ----------
        *dtypes : dtype, optional
            Data type(s) specifying the size and endianness of the data.
        dtype : dtype, optional
            Data type specifying the size and endianness of the data

        Returns
        -------
        data : ndarray or tuple of ndrray
            An array when one dtype is supplied, or a tuple containing one array
            per dtype when multiple dtypes are supplied. The shape of each array
            follows the supplied dtype.

        Raises
        ------
        FortranEOFError
            To signal that no further records are available
        FortranFormattingError
            To signal that the end of the file was encountered
            part-way through a record

        See Also
        --------
        read_reals
        read_ints

        Notes
        -----
        If the record contains a multidimensional array, you can specify
        the size in the dtype. For example::

            INTEGER var(5,4)

        can be read with::

            read_record('(4,5)i4').T

        Note that this function does **not** assume the file data is in Fortran
        column major order, so you need to (i) swap the order of dimensions
        when reading and (ii) transpose the resulting array.

        Alternatively, you can read the data as a 1-D array and handle the
        ordering yourself. For example::

            read_record('i4').reshape(5, 4, order='F')

        For records that contain several variables or mixed types (as opposed
        to single scalar or array types), give them as separate arguments::

            double precision :: a
            integer :: b
            write(1) a, b

            record = f.read_record('<f4', '<i4')
            a = record[0]  # first number
            b = record[1]  # second number

        and if any of the variables are arrays, the shape can be specified as
        the third item in the relevant dtype::

            double precision :: a
            integer :: b(3,4)
            write(1) a, b

            record = f.read_record('<f4', np.dtype(('<i4', (4, 3))))
            a = record[0]
            b = record[1].T

        NumPy also supports a short syntax for this kind of type::

            record = f.read_record('<f4', '(3,3)<i4')

        """
        if dtype is not None:
            dtypes = dtypes + (dtype,)
        elif not dtypes:
            raise ValueError('Must specify at least one dtype')

        first_size = self._read_signed_size(eof_ok=True)

        dtypes = tuple(np.dtype(dtype) for dtype in dtypes)
        block_size = sum(dtype.itemsize for dtype in dtypes)

        if first_size < 0:
            return self._read_subrecords(first_size, dtypes, block_size)

        num_blocks, remainder = divmod(first_size, block_size)
        if remainder != 0:
            raise ValueError(f'Size obtained ({first_size}) is not a multiple of the '
                             f'dtypes given ({block_size}).')

        if len(dtypes) != 1 and first_size != block_size:
            # Fortran does not write mixed type array items in interleaved order,
            # and it's not possible to guess the sizes of the arrays that were written.
            # The user must specify the exact sizes of each of the arrays.
            raise ValueError(f'Size obtained ({first_size}) does not match with the '
                             f'expected size ({block_size}) of multi-item record')

        data = []
        for dtype in dtypes:
            r = np.fromfile(self._fp, dtype=dtype, count=num_blocks)
            if len(r) != num_blocks:
                raise FortranFormattingError(
                    "End of file in the middle of a record")
            if dtype.shape != ():
                # Squeeze outmost block dimension for array items
                if num_blocks == 1:
                    assert r.shape == (1,) + dtype.shape
                    r = r[0]

            data.append(r)

        second_size = self._read_signed_size()
        if first_size != second_size:
            raise ValueError('Sizes do not agree in the header and footer for '
                             'this record - check header dtype')

        # Unpack result
        if len(dtypes) == 1:
            return data[0]
        else:
            return tuple(data)

    def read_ints(self, dtype='i4'):
        """
        Reads a record of a given type from the file, defaulting to an integer
        type (``INTEGER*4`` in Fortran).

        Parameters
        ----------
        dtype : dtype, optional
            Data type specifying the size and endianness of the data.

        Returns
        -------
        data : ndarray
            A 1-D array object.

        See Also
        --------
        read_reals
        read_record

        """
        return self.read_record(dtype)

    def read_reals(self, dtype='f8'):
        """
        Reads a record of a given type from the file, defaulting to a floating
        point number (``real*8`` in Fortran).

        Parameters
        ----------
        dtype : dtype, optional
            Data type specifying the size and endianness of the data.

        Returns
        -------
        data : ndarray
            A 1-D array object.

        See Also
        --------
        read_ints
        read_record

        """
        return self.read_record(dtype)

    def close(self):
        """
        Closes the file.

        It is unsupported to call any other methods off this
        object after closing it. Note that this class supports the 'with'
        statement in modern versions of Python, to call this automatically.
        """
        self._fp.close()

    def __enter__(self):
        return self

    def __exit__(self, type, value, tb):
        self.close()
