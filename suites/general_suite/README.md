# General Benchmark Suite (`suites/general_suite`)

Reproducible, single-source-of-truth 4-way benchmark suite comparing **AetherMC + AetherMesh** against **MOAB DAGMC**, **Double-Down (Embree 4.4)**, **XDG 0.14.1 (Embree 4.4 + MOAB)**, and **Native OpenMC CSG**.

## Directory Structure

```text
suites/general_suite/
├── models/
│   ├── generate_models.cpp   # Conformal 2-manifold CAD .h5m generator (4 models)
│   └── generated/            # Generated .h5m CAD models (gitignored)
├── src/
│   ├── bench_raytracing.cpp  # Unified C++ 4-way ray-tracing, RSS memory & torture tests
│   ├── bench_openmc.py       # OpenMC ENDF/B-VIII.0 CAD + CSG full-transport suite
│   ├── bench_tetmesh.py      # Tet4 scaling (6k-83k) & non-convex hollow annulus suite
│   ├── bench_verification.py # STL -> .amc sphere, PR #9 polygon guards & C++ tests
│   └── report.py             # Generates docs/results/latest_benchmarks.json, charts, docs
├── tests/
│   └── test_suite.py         # Automated pytest verification of models, JSONs & charts
├── results/                  # Raw benchmark JSON artifacts (gitignored)
├── setup_baselines.sh        # Provisions MOAB, Embree 4.4, Double-Down, and XDG 0.14.1
└── run.sh                    # End-to-end suite runner (--mode all | --mode aethermc)
```

## Quick Start

### Standalone AetherMC + AetherMesh Only

```bash
./suites/general_suite/run.sh --mode aethermc --repeats 3 --threads 16
```

### Full 4-Way Baseline Comparison (Existing Local Baselines)

```bash
./suites/general_suite/run.sh --mode all --skip-setup --repeats 3 --threads 16
```

### Clean Workstation Provisioning + Full Run

```bash
./suites/general_suite/run.sh --mode all --repeats 3 --threads 16
```

### Verification Tests

```bash
pytest suites/general_suite/tests/test_suite.py
```

## Portable Discovery & Environment Overrides

All scripts auto-discover sibling repositories (`../AetherMC`), active/named Conda environments (`aethermc-dev`, `openmc-dev`), bundled baseline builds (`suites/general_suite/build/deps`), and `$HOME/openmc_data/*/cross_sections.xml`. Override any path explicitly if your layout differs:

- `OPENMC_CROSS_SECTIONS` — path to `cross_sections.xml`
- `AETHERMC_SRC` / `AETHERMC_BUILD` / `AETHERMC_OPENMC` / `AETHERMC_PY`
- `MOAB_ROOT` / `DD_ROOT` / `EMBREE_ROOT` / `XDG_ROOT` / `XDG_OPENMC` (for `--mode all --skip-setup`)

