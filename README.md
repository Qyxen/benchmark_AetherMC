# AetherMC Benchmarks (`benchmark_AetherMC`)

Official reproducible benchmark and verification repository comparing **AetherMC** and **AetherMesh** against **MOAB DAGMC**, **Double-Down (Embree 4.4)**, **XDG 0.14.1 (Embree 4.4 + MOAB)**, and **Native OpenMC CSG**.

## Suite Overview

| Component | Target | Purpose |
| :--- | :--- | :--- |
| [suites/general_suite](suites/general_suite/README.md) | 4-Way CAD, OpenMC ENDF/B-VIII.0, AetherMesh & Verification | Single clean unified benchmark harness reproducing all tables and figures |
| [docs/benchmarks.md](docs/benchmarks.md) | Auto-generated report | Verified live results, speedup tables, and publication charts |
| [docs/methodology.md](docs/methodology.md) | Benchmark methodology | Fair volume resolution, isolated RSS, finite vs `INF`, and PR #9 ASD policies |

## Reproduce All Benchmarks

```bash
# Run full 4-way comparison using existing local baselines:
./suites/general_suite/run.sh --mode all --skip-setup --repeats 3 --threads 16

# Or run standalone AetherMC + AetherMesh benchmarks (zero MOAB/Embree/XDG needed):
./suites/general_suite/run.sh --mode aethermc --repeats 3 --threads 16

# Verify models, outputs, and charts:
pytest suites/general_suite/tests/test_suite.py
```
