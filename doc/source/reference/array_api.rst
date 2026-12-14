.. _array-api:

Support for Alternative Array Libraries
=======================================

Many of SciPy's functions and classes support arrays from libraries beyond
NumPy. This support has its foundation in the `Python array API standard
<https://data-apis.org/array-api/latest/index.html>`_, which specifies a
NumPy-like collection of primitive array operations along with rules for their
behavior which Python array libraries can choose to adopt. Functions and classes
in SciPy that can be implemented entirely in terms of these primitives following
certain idioms associated with the standard [#]_ can be used just like
first-class members [#]_ of any array library that has adopted the standard,
including CuPy, PyTorch, and JAX [#]_. We will refer to such libraries as array
API backends or simply backends for short.

SciPy employs strategies complementary to the array API standard to expand
support to functions and classes which cannot be implemented in an effective
manner following array API idioms. In some cases, this leads to second-class
support, where a function will accept and return arrays from a given backend,
but not be able to take advantage of advanced features such as JIT compilation
or automatic differentiation. Alternative backend support is an area of highly
active development in SciPy, and we intend to prioritize this development based
on user need. If there is a part of SciPy which is not currently supported for a
given backend or which does not have the level of support you require, please
raise an issue and let us know about your use case.

This support applies to many functions which have parameters documented as
accepting an 'array' or 'array_like'. For detailed information on which
functions are supported, see :ref:`array-api-coverage`.

If you are interested in contributing to SciPy's alternative array API backend
support, or in learning more about how it works, see :ref:`dev-arrayapi`.

Example Usage
-------------

TODO:

- Explain that many replaces require arrays, not array-likes, when using non-NumPy arrays
- Explain (lack of) mixed namespace support

For more information, see the contributor guide entry: 

TODO:

- Explain how to use MArray where it is supported?
- Explain how to use JAX with SciPy idiomatically?

This clustering example shows usage with PyTorch tensors as inputs and return
values:

.. code:: python

    >>> import torch
    >>> from scipy.cluster.vq import vq
    >>> code_book = torch.tensor([[1., 1., 1.],
    ...                           [2., 2., 2.]])
    >>> features  = torch.tensor([[1.9, 2.3, 1.7],
    ...                           [1.5, 2.5, 2.2],
    ...                           [0.8, 0.6, 1.7]])
    >>> code, dist = vq(features, code_book)
    >>> code
    tensor([1, 1, 0], dtype=torch.int32)
    >>> dist
    tensor([0.4359, 0.7348, 0.8307])

.. _array-api-coverage:

API Coverage
------------

The below tables show the current state of alternative backend support across
SciPy's modules. Public functions, function-like callables, and classes are
included in the tables. Parts of the public API which are deemed out-of-scope
are excluded from consideration when calculating coverage percentages. If a
module or submodule contains no in-scope functions, it is excluded from the
tables. For example, `scipy.datasets` is excluded because its contents are
considered out-of-scope.

.. toctree::
   :hidden:

   cluster.vq <array_api_modules_tables/cluster_vq>
   cluster.hierarchy <array_api_modules_tables/cluster_hierarchy>
   constants <array_api_modules_tables/constants>
   differentiate <array_api_modules_tables/differentiate>
   fft <array_api_modules_tables/fft>
   integrate <array_api_modules_tables/integrate>
   interpolate <array_api_modules_tables/interpolate>
   linalg <array_api_modules_tables/linalg>
   linalg.interpolative <array_api_modules_tables/linalg_interpolative>
   ndimage <array_api_modules_tables/ndimage>
   optimize <array_api_modules_tables/optimize>
   optimize.elementwise <array_api_modules_tables/optimize_elementwise>
   signal <array_api_modules_tables/signal>
   signal.windows <array_api_modules_tables/signal_windows>
   sparse <array_api_modules_tables/sparse>
   sparse.linalg <array_api_modules_tables/sparse_linalg>
   sparse.csgraph <array_api_modules_tables/sparse_csgraph>
   spatial <array_api_modules_tables/spatial>
   spatial.distance <array_api_modules_tables/spatial_distance>
   spatial.transform <array_api_modules_tables/spatial_transform>
   special <array_api_modules_tables/special>
   stats <array_api_modules_tables/stats>
   stats.contingency <array_api_modules_tables/stats_contingency>
   stats.qmc <array_api_modules_tables/stats_qmc>

Support on CPU
~~~~~~~~~~~~~~

.. array-api-support-per-module::
   :backend_type: cpu
   :cluster.vq: array_api_support_cluster_vq_cpu
   :cluster.hierarchy: array_api_support_cluster_hierarchy_cpu
   :constants: array_api_support_constants_cpu
   :differentiate: array_api_support_differentiate_cpu
   :fft: array_api_support_fft_cpu
   :integrate: array_api_support_integrate_cpu
   :interpolate: array_api_support_interpolate_cpu
   :linalg: array_api_support_linalg_cpu
   :linalg.interpolative: array_api_support_linalg_interpolative_cpu
   :ndimage: array_api_support_ndimage_cpu
   :optimize: array_api_support_optimize_cpu
   :optimize.elementwise: array_api_support_optimize_elementwise_cpu
   :signal: array_api_support_signal_cpu
   :signal.windows: array_api_support_signal_windows_cpu
   :sparse: array_api_support_sparse_cpu
   :sparse.linalg: array_api_support_sparse_linalg_cpu
   :sparse.csgraph: array_api_support_sparse_csgraph_cpu
   :spatial: array_api_support_spatial_cpu
   :spatial.distance: array_api_support_spatial_distance_cpu
   :spatial.transform: array_api_support_spatial_transform_cpu
   :special: array_api_support_special_cpu
   :stats: array_api_support_stats_cpu
   :stats.contingency: array_api_support_stats_contingency_cpu
   :stats.qmc: array_api_support_stats_qmc_cpu

Support on GPU
~~~~~~~~~~~~~~

.. array-api-support-per-module::
   :backend_type: gpu
   :cluster.vq: array_api_support_cluster_vq_gpu
   :cluster.hierarchy: array_api_support_cluster_hierarchy_gpu
   :constants: array_api_support_constants_gpu
   :differentiate: array_api_support_differentiate_gpu
   :fft: array_api_support_fft_gpu
   :integrate: array_api_support_integrate_gpu
   :interpolate: array_api_support_interpolate_gpu
   :linalg: array_api_support_linalg_gpu
   :linalg.interpolative: array_api_support_linalg_interpolative_gpu
   :ndimage: array_api_support_ndimage_gpu
   :optimize: array_api_support_optimize_gpu
   :optimize.elementwise: array_api_support_optimize_elementwise_gpu
   :signal: array_api_support_signal_gpu
   :signal.windows: array_api_support_signal_windows_gpu
   :sparse: array_api_support_sparse_gpu
   :sparse.linalg: array_api_support_sparse_linalg_gpu
   :sparse.csgraph: array_api_support_sparse_csgraph_gpu
   :spatial: array_api_support_spatial_gpu
   :spatial.distance: array_api_support_spatial_distance_gpu
   :spatial.transform: array_api_support_spatial_transform_gpu
   :special: array_api_support_special_gpu
   :stats: array_api_support_stats_gpu
   :stats.contingency: array_api_support_stats_contingency_gpu
   :stats.qmc: array_api_support_stats_qmc_gpu

Support with JIT
~~~~~~~~~~~~~~~~

.. array-api-support-per-module::
   :backend_type: jit
   :cluster.vq: array_api_support_cluster_vq_jit
   :cluster.hierarchy: array_api_support_cluster_hierarchy_jit
   :constants: array_api_support_constants_jit
   :differentiate: array_api_support_differentiate_jit
   :fft: array_api_support_fft_jit
   :integrate: array_api_support_integrate_jit
   :interpolate: array_api_support_interpolate_jit
   :linalg: array_api_support_linalg_jit
   :linalg.interpolative: array_api_support_linalg_interpolative_jit
   :ndimage: array_api_support_ndimage_jit
   :optimize: array_api_support_optimize_jit
   :optimize.elementwise: array_api_support_optimize_elementwise_jit
   :signal: array_api_support_signal_jit
   :signal.windows: array_api_support_signal_windows_jit
   :sparse: array_api_support_sparse_jit
   :sparse.linalg: array_api_support_sparse_linalg_jit
   :sparse.csgraph: array_api_support_sparse_csgraph_jit
   :spatial: array_api_support_spatial_jit
   :spatial.distance: array_api_support_spatial_distance_jit
   :spatial.transform: array_api_support_spatial_transform_jit
   :special: array_api_support_special_jit
   :stats: array_api_support_stats_jit
   :stats.contingency: array_api_support_stats_contingency_jit
   :stats.qmc: array_api_support_stats_qmc_jit


.. [#] For more information on these idioms, see :ref:`dev-arrayapi`.

.. [#] By first-class members of an array-library, we mean that library specific
       features such as JIT compilation and automatic differentiation will work
       out-of-the-box. Note that at the moment only the former is tested and
       documented in SciPy, and only for JAX.

.. [#] Technically, though CuPy, PyTorch, and JAX have each made substantial progress
       towards fully adopting the standard, there are still small gaps in compatibility
       which are papered over with compatibility wrappers in the package
       `array_api_compat <https://data-apis.org/array-api-compat/>`_. Knowledge of this
       compatibility machinery is not necessary to use SciPy with alternative array
       libraries.
