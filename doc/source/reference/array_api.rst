.. _array-api:

Support for Alternative Array Libraries
=======================================

Historically, `NumPy <https://numpy.org/>`_ arrays have been the primary data
structure used throughout SciPy. Now, many of SciPy's functions and classes
support arrays from other Python array libraries such as `CuPy
<https://cupy.dev/>`_, `PyTorch <https://pytorch.org/>`_ and
`JAX <https://docs.jax.dev/en/latest/>`_. This support has its foundation in the
`Python array API standard
<https://data-apis.org/array-api/latest/index.html>`_, which specifies a
NumPy-like collection of primitive array operations along with rules for their
behavior which Python array libraries can choose to adopt. Functions and classes
in SciPy that are implemented entirely in terms of these primitives [#]_ can
be used just like first-class members [#]_ of any array library that has adopted
the standard. We will refer to such libraries as array API backends or simply
backends for short.

SciPy employs various strategies to add alternative backend support to functions
and classes which cannot be effectively implemented in terms of the standard's
primitives alone. In some cases, this leads to a kind of 'second-class' support,
where a function will accept and return arrays from a given backend, but not be
able to take advantage of advanced features such as JIT compilation or automatic
differentiation. Alternative backend support is an area of highly active
development in SciPy, and we intend to prioritize this development based on user
need. If there is a part of SciPy which is not currently supported for a given
backend or which does not have the level of support you require, please raise an
issue and let us know about your use case.

This support applies to many functions which have parameters documented as
accepting an 'array' or 'array_like'. For detailed information on which
functions are supported, see :ref:`array-api-coverage`.

If you are interested in contributing to SciPy's alternative backend
support, or in learning more about how it works, see :ref:`dev-arrayapi`.


Example Usage
-------------

Array type in equals array type out
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The main principle is *"array type in equals array type out"*. If a function
receives NumPy arrays as inputs, its array outputs will also be NumPy arrays.
If it receives PyTorch tensors, its array outputs will be PyTorch tensors.
And so on. There is no need for users to directly configure the choice of
backend.

Here's an example with `scipy.special.logsumexp`, which computes the logarithm
of a sum of exponentials in a numerically stable manner.

.. code:: python

   >>> import numpy as np
   >>> import torch
   >>> from scipy.special import logsumexp
   >>> x = np.array([[1000., 1001.], [1002., 1003.]])
   >>> logsumexp(x, axis=1)
   array([1001.31326169, 1003.31326169])
   >>> x = torch.tensor([[1000., 1001.], [1002., 1003.]],
   ...                  dtype=torch.float64)
   >>> logsumexp(x, axis=1)
   tensor([1001.3133, 1003.3133], dtype=torch.float64)


When a function accepts multiple arrays as inputs, they must all come from
the same backend. SciPy does not implicitly convert arrays from one backend
to another. For example, ``logsumexp`` accepts an optional array of weights
``b``.

.. code:: python

   >>> b = torch.tensor([0.25, 0.75], dtype=torch.float64)
   >>> logsumexp(x, b=b, axis=1)
   tensor([1000.8280, 1002.8280], dtype=torch.float64)

Attempting to use a NumPy array for the weights while keeping ``x`` as a
PyTorch tensor results in an error.

.. code:: python

   >>> b = np.array([0.25, 0.75])
   >>> logsumexp(x, b=b, axis=1)
   Traceback (most recent call last):
       ...
   TypeError: Multiple namespaces for array inputs: ...

`array_like <https://numpy.org/doc/stable/glossary.html#term-array_like>`_ inputs
such as lists and tuples of numeric values can only be used together with NumPy
arrays.

.. code:: python

   >>> x = np.array([[1000., 1001.], [1002., 1003.]])
   >>> b = [0.25, 0.75]
   >>> logsumexp(x, b=b, axis=1)
   array([1000.82798894, 1002.82798894])
   >>> x = torch.tensor([[1000., 1001.], [1002., 1003.]],
   ...                  dtype=torch.float64)
   >>> logsumexp(x, b=b, axis=1)
   Traceback (most recent call last):
       ...
   TypeError: Multiple namespaces for array inputs: ...

When using an alternative backend, such inputs must first be explicitly
converted to arrays of that backend.

.. code:: python

   >>> b = torch.asarray(b, dtype=torch.float64)
   >>> logsumexp(x, b=b, axis=1)
   tensor([1000.8280, 1002.8280], dtype=torch.float64)


The intention, however, is for Python scalars to be usable with arrays
from any backend. The rules governing type promotion when mixing
arrays and Python scalars are specified by the Python array API
standard's
`Type Promotion Rules <https://data-apis.org/array-api/latest/API_specification/type_promotion.html#mixing-arrays-with-python-scalars>`_.

.. code:: python

   >>> logsumexp(x, b=2., axis=1)
   tensor([1002.0064, 1004.0064], dtype=torch.float64)


Functions and other callables with alternative backend support are more strict
with their inputs than was historically the case in SciPy. Passing ``np.matrix`` instances,
NumPy object and string arrays, and (outside of `scipy.stats` where support is deprecated)
NumPy masked arrays will now raise an error. For situations where masked arrays
are needed, we recommend using
`MArray <https://scipy.github.io/devdocs/tutorial/stats/missing_data.html#the-modern-option-marray>`_.


JIT compilation and automatic differentiation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The following example is illustrative of what's possible for parts of SciPy with
first-class alternative backend support through the Python array API
standard. The automatic differentiation shown off here is not yet tested or
systematically documented in SciPy for any backends. A similar example could also be
set up with PyTorch's autograd features.

Consider a robotic arm consisting of two links of unit length, connected
by joints which rotate about the z-axis. Given the joint angles, we can
compute the position of the end of the arm using `scipy.spatial.transform.RigidTransform` and
`scipy.spatial.transform.Rotation`.

.. code:: python

   >>> import jax
   >>> import jax.numpy as jnp
   >>> from scipy.spatial.transform import RigidTransform, Rotation
   >>> arm_link = RigidTransform.from_translation(jnp.array([1., 0., 0.]))
   >>>
   >>> def endpoint(angles):
   ...     shoulder = RigidTransform.from_rotation(Rotation.from_euler('z', angles[0]))
   ...     elbow = RigidTransform.from_rotation(Rotation.from_euler('z', angles[1]))
   ...     return (shoulder * arm_link * elbow * arm_link).translation
   >>>
   >>> angles = jnp.array([0.2, 1.0])
   >>> endpoint(angles)
   Array([1.3424243, 1.1307083, 0. ], dtype=float32)

Now suppose we wish to solve the inverse problem: find the joint angles
which place the end of the arm at a specified target position. We can
formulate this as an optimization problem and use JAX to construct a
JIT-compiled function which evaluates both the objective function and
its gradient.

.. code:: python

   >>> target = jnp.array([1., 1., 0.])
   >>>
   >>> def loss(angles):
   ...     return jnp.sum((endpoint(angles) - target)**2)
   >>>
   >>> loss_and_grad = jax.jit(jax.value_and_grad(loss))

We can then use gradient descent to solve the inverse kinematics problem.

.. code:: python

   >>> for _ in range(100):
   ...     value, gradient = loss_and_grad(angles)
   ...     angles = angles - 0.2 * gradient
   >>>
   >>> print(jnp.rad2deg(angles))
   [1.2026555e-05 8.9999985e+01]
   >>> print(endpoint(angles))
   [1.0000002 1.0000004 0.]

.. _array-api-coverage:

API Coverage
------------

The tables below show the current state of alternative backend support across
SciPy's modules. Public functions, function-like callables, and classes are
included in the tables. Parts of the public API which are deemed out-of-scope
are excluded from consideration when calculating coverage percentages. If a
module or submodule contains no in-scope functions, it is excluded from the
tables. For example, `scipy.datasets` is excluded because its contents are
considered out-of-scope. Docstrings for individual public functions and classes
also have tables documenting alternative backend support.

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


.. [#] Strictly speaking, it is not enough to implement the function in terms
       of these primitives, but also to follow certain idioms that have grown
       up around the standard. For more information see :ref:`dev-arrayapi`.

.. [#] By first-class members of an array library, we mean that library-specific
       features such as JIT compilation, automatic differentiation, and/or
       GPU acceleration will work out-of-the-box. Note that at the moment
       only GPU acceleration and JIT compilation are tested and documented in
       SciPy, and the latter only with JAX.
