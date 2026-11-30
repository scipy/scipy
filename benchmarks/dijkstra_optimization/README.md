# Dijkstra optimization experiment

## Contract recorded before optimization

Baseline: official SciPy commit `9b093b82af8ffbc0ef8256af5ef57482c46e8926`.

The primary benchmark is the entire pre-existing
`benchmarks/benchmarks/sparse_csgraph_dijkstra.py` module: the 12 `Dijkstra`
cases and all 12 `DijkstraDensity` cases, including the extra-slow size 1000
cases. Do not delete slowdowns, redefine the baseline, or count graph
construction as computation. Report per-case median wall time, all samples,
and the geometric mean of speedups. The requested 10x target is checked both
per case and in aggregate. Separate new large sparse workloads from this
primary benchmark. A 100x result on a specialized workload does not establish
a general 100x improvement.

All comparisons use the same machine, compiler options, Cython version,
input objects, public entry points, and output options. Build unmodified
baseline and candidate Cython modules separately, without changing the
installed SciPy. Include validation, CSR conversion, and result allocation in
timed calls. Warm up, alternate baseline/candidate order, and collect repeated
samples. Compare distances before timing; validate predecessor paths rather
than expecting identical choices among tied paths.

## Scope and validation

Preserve the public API and nonnegative shortest-path semantics, source and
predecessor conventions, output shapes, sparse explicit zeros, duplicate
edges, read-only/strided inputs, finite distance limits, and multi-source
behavior. Test Johnson and Yen when touching their shared weighted kernel.
Use existing tests, independent small-graph reference algorithms, and
adversarial regressions. State the limits of any partial build or platform
coverage. Do not claim upstream acceptance or speed targets not measured.

Working branch: `perf/dijkstra-20261130` in `ZelinZhu-Richard/scipy`.
Implementation, regression tests, and ASV benchmarks are intended for an
upstream patch. This directory retains the reproducible experiment and
progress evidence separately from that patch. The work uses AI assistance;
any future upstream PR must include SciPy's required AI declaration.
