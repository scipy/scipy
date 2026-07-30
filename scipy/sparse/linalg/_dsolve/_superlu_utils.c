/* Should be imported before Python.h */

#include <Python.h>

#define NO_IMPORT_ARRAY
#define PY_ARRAY_UNIQUE_SYMBOL _scipy_sparse_superlu_ARRAY_API

#include "_superluobject.h"
#include <setjmp.h>


/* Abort to be used inside the superlu module so that memory allocation
   errors don't exit Python and memory allocated internal to SuperLU is freed.
   Calling program should deallocate (using SUPERLU_FREE) all memory that could have
   been allocated.  (It's ok to FREE unallocated memory)---will be ignored.
*/

static SuperLUGlobalObject *get_tls_global(void)
{
    PyObject *thread_dict;
    SuperLUGlobalObject *obj;
    const char *key = "scipy.sparse.linalg._dsolve._superlu.__global_object";

    thread_dict = PyThreadState_GetDict();
    if (thread_dict == NULL) {
        /* Should never happen */
        PyErr_SetString(PyExc_SystemError, "no thread state obtained");
        return NULL;
    }

    obj = (SuperLUGlobalObject*)PyDict_GetItemString(thread_dict, key);
    if (obj && Py_TYPE(obj) == &SuperLUGlobalType) {
        return obj;
    }

    obj = (SuperLUGlobalObject*)PyObject_New(SuperLUGlobalObject, &SuperLUGlobalType);
    if (obj == NULL) {
        return (SuperLUGlobalObject*)PyErr_NoMemory();
    }
    obj->memory_dict = PyDict_New();
    obj->jmpbuf_valid = 0;
    if (obj->memory_dict == NULL) {
        Py_DECREF(obj);
        return NULL;
    }

    if (PyDict_SetItemString(thread_dict, key, (PyObject *)obj) < 0) {
        Py_DECREF(obj);
        return NULL;
    }

    /*
        Py_DECREF is added because get_tls_global returns
        borrowed reference. This avoids memory leak of obj.
    */
    Py_DECREF(obj);
    return obj;
}

jmp_buf *superlu_python_jmpbuf(void)
{
    SuperLUGlobalObject *g;

    g = get_tls_global();
    if (g == NULL) {
        abort();
    }
    g->jmpbuf_valid = 1;
    return &g->jmpbuf;
}

PyObject *superlu_start_thread_memory_scope(void)
{
    SuperLUGlobalObject *g;
    PyObject *saved_tracker;
    PyObject *replacement;

    g = get_tls_global();
    if (g == NULL) {
        return NULL;
    }
    replacement = PyDict_New();
    if (replacement == NULL) {
        return NULL;
    }
    saved_tracker = g->memory_dict;
    g->memory_dict = replacement;
    return saved_tracker;
}

PyObject *superlu_swap_thread_memory_tracker(PyObject *tracker)
{
    SuperLUGlobalObject *g;
    PyObject *replaced_tracker;

    if (!PyDict_Check(tracker)) {
        PyErr_SetString(PyExc_TypeError, "memory tracker must be a dictionary");
        return NULL;
    }
    g = get_tls_global();
    if (g == NULL) {
        return NULL;
    }
    Py_INCREF(tracker);
    replaced_tracker = g->memory_dict;
    g->memory_dict = tracker;
    return replaced_tracker;
}

void superlu_python_module_abort(char *msg)
{
    SuperLUGlobalObject *g;
    NPY_ALLOW_C_API_DEF;

    NPY_ALLOW_C_API;
    g = get_tls_global();
    if (g == NULL) {
        /* We have to longjmp (or SEGV results), but the
           destination is not known --- no choice but abort.
           However, this should never happen.
        */
        abort();
    }
    PyErr_SetString(PyExc_RuntimeError, msg);

    if (!g->jmpbuf_valid) {
        abort();
    }

    g->jmpbuf_valid = 0;
    NPY_DISABLE_C_API;

    longjmp(g->jmpbuf, -1);
}

void *superlu_python_module_malloc(size_t size)
{
    SuperLUGlobalObject *g;
    PyObject *key = NULL;
    void *mem_ptr;
    NPY_ALLOW_C_API_DEF;

    NPY_ALLOW_C_API;
    g = get_tls_global();
    if (g == NULL) {
        return NULL;
    }
    mem_ptr = PyMem_RawMalloc(size);
    if (mem_ptr == NULL) {
        NPY_DISABLE_C_API;
        return NULL;
    }
    key = PyLong_FromVoidPtr(mem_ptr);
    if (key == NULL)
        goto fail;
    if (PyDict_SetItem(g->memory_dict, key, Py_None))
        goto fail;
    Py_DECREF(key);
    NPY_DISABLE_C_API;

    return mem_ptr;

  fail:
    Py_XDECREF(key);
    NPY_DISABLE_C_API;
    PyMem_RawFree(mem_ptr);
    superlu_python_module_abort
        ("superlu_malloc: Cannot set dictionary key value in malloc.");
    return NULL;

}

void superlu_python_module_free(void *ptr)
{
    SuperLUGlobalObject *g;
    PyObject *key;
    PyObject *exc;
    NPY_ALLOW_C_API_DEF;

    if (ptr == NULL)
        return;

    NPY_ALLOW_C_API;
    g = get_tls_global();
    if (g == NULL) {
        abort();
    }
    exc = PyErr_GetRaisedException();
    key = PyLong_FromVoidPtr(ptr);
    /* This will only free the pointer if it could find it in the dictionary
     * of already allocated pointers --- thus after abort, the module can free all
     * the memory that "might" have been allocated to avoid memory leaks on abort
     * calls. If the key cannot be created, leave the pointer in the dictionary.
     * The dictionary owner frees residual tracked allocations during deallocation.
     */
    if (key != NULL) {
        if (!PyDict_DelItem(g->memory_dict, key)) {
            PyMem_RawFree(ptr);
        }
        Py_DECREF(key);
    }
    PyErr_SetRaisedException(exc);
    NPY_DISABLE_C_API;
}


void superlu_free_tracked_allocations(PyObject *tracker)
{
    PyObject *key, *value;
    Py_ssize_t pos = 0;

    while (PyDict_Next(tracker, &pos, &key, &value)) {
        void *ptr;
        ptr = PyLong_AsVoidPtr(key);
        PyMem_RawFree(ptr);
    }
    PyDict_Clear(tracker);
}


static void SuperLUGlobal_dealloc(SuperLUGlobalObject *self)
{
    if (self->memory_dict != NULL) {
        superlu_free_tracked_allocations(self->memory_dict);
    }

    Py_XDECREF(self->memory_dict);
    PyObject_Del(self);
}


PyTypeObject SuperLUGlobalType = {
    PyVarObject_HEAD_INIT(NULL, 0)
    .tp_name = "_SuperLUGlobal",
    .tp_basicsize = sizeof(SuperLUGlobalObject),
    .tp_dealloc = (destructor)SuperLUGlobal_dealloc,
    .tp_flags = Py_TPFLAGS_DEFAULT,
};


/*
 * Stub for error handling; does nothing, as we don't want to spew debug output.
 */

void input_error(char *srname, int *info)
{
}

/*
 * Stubs for Harwell Subroutine Library functions that SuperLU tries to call.
 */

void mc64id_(int *a)
{
    superlu_python_module_abort("chosen functionality not available");
}

void mc64ad_(int *a, int *b, int *c, int d[], int e[], double f[],
             int *g, int h[], int *i, int j[], int *k, double l[],
             int m[], int n[])
{
    superlu_python_module_abort("chosen functionality not available");
}
