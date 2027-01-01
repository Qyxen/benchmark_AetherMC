# General Benchmark Suite

This suite groups the existing AetherMC benchmarks across representative
fission-reactor and tokamak models. It compares raw geometry ray tracing,
OpenMC transport, and unstructured tetrahedral mesh tallies.

The AetherMC source repository is expected at `../AetherMC` beside the
`benchmark_AetherMC` directory. Set `AETHERMC_ROOT` or pass `--aethermc-root`
to the shell runners if it is elsewhere.

## Structure

| Path | Contents |
| --- | --- |
| `benchmarks/ray_tracing/` | Raw ray-tracing performance and engine comparison programs. |
| `benchmarks/transport/` | Continuous-energy OpenMC transport runner. |
| `benchmarks/tetmesh/` | Unstructured tetrahedral mesh tally runner. |
| `models/generators/` | Source for the generated reactor models. |
| `models/generated/fission/` | Generated PWR assembly and pebble-bed `.h5m` models. |
| `models/generated/tokamak/` | Generated tokamak blanket `.h5m` model. |
| `scripts/` | Turnkey setup and benchmark runners. |
| `build/` | Build products and optional baseline source/build trees. |
| `results/` | OpenMC run directories and benchmark output. |

Generated directories are created when needed and are excluded from version
control by this suite's `.gitignore`.

## Run

The runners require Conda and an OpenMC ENDF/B-VIII.0 `cross_sections.xml`.
Run them from this suite directory:

```bash
cd /path/to/benchmark_AetherMC/suites/general_suite
OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml \
  ./scripts/run_aethermc_only.sh
```

This creates or reuses the zero-MOAB AetherMC environment, builds AetherMC's
OpenMC integration, and runs the STL-to-AMC integration and tetrahedral mesh
benchmarks. If the generated reactor models already exist, it also runs the
raw ray-tracing and reactor transport benchmarks.

To generate the reactor models and run all available engine comparisons:

```bash
OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml \
  ./scripts/run_all_baselines.sh
```

Both scripts support `--threads N`, `--jobs N`, `--xs PATH`,
`--models-dir DIR`, `--aethermc-root DIR`, and `--help`. The full comparison
also supports `--skip-setup`.

After each successful section, its runner writes machine-readable output under
[`docs/results/latest_benchmarks.json`](../../docs/results/latest_benchmarks.json)
and regenerates the corresponding section in
[`docs/benchmarks.md`](../../docs/benchmarks.md). The generated JSON and run
directories remain ignored; the latest-results JSON is kept with the docs so
individual reruns preserve measurements from sections run earlier.

The reactor model generator writes:

```text
models/generated/
├── fission/
│   ├── pwr_assembly.h5m
│   └── pebble_bed.h5m
└── tokamak/
    └── tokamak_blanket.h5m
```

The STL-to-AMC integration test remains in AetherMC's own test suite; this
project's wrapper runs it without adding a dependency from AetherMC back to this
benchmark project. This project's [full benchmark guide](../../docs/benchmarks.md)
includes benchmark methodology, reproduction instructions, and results with
their provenance.
