# Benchmark Methodology

## Raw CAD ray tracing

The raw ray-tracing program
([`run_raw_raytracing.cpp`](../suites/general_suite/benchmarks/ray_tracing/run_raw_raytracing.cpp))
loads each reactor `.h5m` geometry, samples interior positions, isotropic
directions, and finite collision distances, then times batch ray queries.

The run reported here used 250,000 rays per model. The ray generator uses
`std::mt19937_64` with seed `777`. Each geometry was measured in:

- **Faceted (Q8):** analytic surface distillation disabled.
- **Full (ASD):** analytic surface distillation enabled.

For each mode, the program reports:

- **1T fin / INF:** nanoseconds per ray for finite maximum distance and
  unbounded rays, respectively.
- **16T fin / INF:** aggregate throughput in million rays per second.
- **Build:** engine build time in milliseconds.
- **Memory:** engine-reported memory in MiB.
- **Miss:** number of sampled rays for which the unbounded query returned no
  surface.

The finite-distance distribution is exponential with a mean free path (MFP)
chosen per geometry. The unbounded query is a separate workload used to
measure boundary-search behavior.

## Reproducing the raw run

From `suites/general_suite/`, with a built AetherMC C++ library and the three
`.h5m` models available:

```bash
g++ -O3 -std=c++17 -march=native -fopenmp \
  -I"$AETHERMC_ROOT/include" \
  benchmarks/ray_tracing/run_raw_raytracing.cpp \
  -L"$AETHERMC_ROOT/build" -laethermc \
  -Wl,-rpath,"$AETHERMC_ROOT/build" \
  -o build/run_raw_raytracing

OMP_NUM_THREADS=16 build/run_raw_raytracing \
  models/generated/fission/pwr_assembly.h5m 1.5
OMP_NUM_THREADS=16 build/run_raw_raytracing \
  models/generated/tokamak/tokamak_blanket.h5m 12.0
OMP_NUM_THREADS=16 build/run_raw_raytracing \
  models/generated/fission/pebble_bed.h5m 8.0
```

For formal comparisons, run multiple repetitions on an otherwise idle machine,
record the full environment, and report variation (such as median and
interquartile range). The result page records this initial run as a single
sample; its timings should not be treated as a universal performance baseline.

## OpenMC transport and tetmesh

The transport and tetrahedral mesh runners need OpenMC-compatible nuclear
cross-section data. Set `OPENMC_CROSS_SECTIONS` to a valid `cross_sections.xml`
before running the scripts documented in the
[general suite guide](../suites/general_suite/README.md). Those physics results
are intentionally omitted until an actual run can be completed.
