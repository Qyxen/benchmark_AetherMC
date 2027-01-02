# Benchmarks & Verification
> **Single-Source-of-Truth Reproducible Benchmark Report**  
> Generated automatically on **2027-01-02 07:59 UTC** from `suites/general_suite/run.sh`  
> Hardware: `AMD Ryzen 7 8745H with Radeon 780M Graphics` (`Linux 7.0.0-56-generic`, `x86_64`)
## Overview & Fair Methodology
All timing measurements use **median of repeated runs** (`repeats >= 3`), pinned OpenMP thread placement (`OMP_PROC_BIND=close`), **native engine volume resolution** (`find_volume()` / `point_in_volume()` per engine so cross-engine boundary conventions never skew ray counts), isolated **process-level peak RSS delta (`MiB`)**, and live **ENDF/B-VIII.0** nuclear data.

Both AetherMC configurations are evaluated explicitly:
- **AetherMC (Default Faceted)**: Strict polygon-preserving `QuadPack8 + NC-BVH8 + CSDF` (`enable_analytic_surfaces = false`, default since PR #9) guaranteeing bitwise faceted ray-tracing parity against Embree 4.
- **AetherMC (Opt-in ASD)**: Explicit `enable_analytic_surfaces = true` / `AETHERMC_ANALYTIC=1` accelerating true analytic cylinders/spheres while still preserving hex/oct prisms and non-analytic freeform meshes (`0%` distilled on the 5-period W7-X Stellarator).
## 1. 4-Way Standalone C++ CAD Ray-Tracing, Memory & Parity
Shared pool of **200,000 interior rays** per model (**3 repeats**, **1 thread** and **16 threads**), testing both **finite collision-limited** distances and **unbounded `INF`** queries.

![4-Way CAD Ray-Tracing Comparison](assets/cad_raytracing_comparison.png)

| CAD Model | Engine | 1T Finite / INF (ns) | 16T Finite / INF (Mray/s) | Peak RSS (MiB) | Misses | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **PWR 7x7 Assembly** (35,328 tris) | MOAB DAGMC | 4021.7 / 5945.3 | **2.4 / 1.6** | 8.1 | 0 | Legacy OBBTree |
| **PWR 7x7 Assembly** (35,328 tris) | Double-Down (Embree 4) | 177.6 / 251.4 | **52.1 / 38.7** | 21.3 | 0 | Embree 4.4 baseline |
| **PWR 7x7 Assembly** (35,328 tris) | XDG 0.14.1 (Embree 4) | 217.2 / 321.3 | **46.3 / 33.0** | 19.0 | 0 | MOAB + Embree 4.4 |
| **PWR 7x7 Assembly** (35,328 tris) | AetherMC (Default Faceted) | 120.2 / 134.2 | **72.7 / 84.8** | 34.2 | 0 | **1.87x** 1T / **2.19x** 16T INF vs DD, Parity `0/200000`, Torture `0/20000` |
| **PWR 7x7 Assembly** (35,328 tris) | AetherMC (Opt-in ASD) | 94.9 / 88.7 | **85.8 / 130.5** | 5.6 | 0 | `99` analytic vols, **1.87x** 1T Fin vs DD |
| **ITER D-Torus Tokamak** (102,424 tris) | MOAB DAGMC | 2474.3 / 6811.0 | **1.2 / 0.5** | 16.7 | 0 | Legacy OBBTree |
| **ITER D-Torus Tokamak** (102,424 tris) | Double-Down (Embree 4) | 286.1 / 886.4 | **41.2 / 17.3** | 56.2 | 0 | Embree 4.4 baseline |
| **ITER D-Torus Tokamak** (102,424 tris) | XDG 0.14.1 (Embree 4) | 293.6 / 823.9 | **41.0 / 13.6** | 44.3 | 0 | MOAB + Embree 4.4 |
| **ITER D-Torus Tokamak** (102,424 tris) | AetherMC (Default Faceted) | 163.8 / 371.1 | **76.2 / 33.3** | 46.6 | 0 | **2.39x** 1T / **1.92x** 16T INF vs DD, Parity `0/200000`, Torture `0/20000` |
| **ITER D-Torus Tokamak** (102,424 tris) | AetherMC (Opt-in ASD) | 80.4 / 134.9 | **97.8 / 86.0** | 8.4 | 0 | `5` analytic vols, **3.56x** 1T Fin vs DD |
| **Pebble-Bed HTGR** (176,304 tris) | MOAB DAGMC | 2739.5 / 5327.3 | **1.2 / 0.7** | 24.4 | 0 | Legacy OBBTree |
| **Pebble-Bed HTGR** (176,304 tris) | Double-Down (Embree 4) | 298.6 / 577.2 | **39.7 / 22.7** | 94.8 | 0 | Embree 4.4 baseline |
| **Pebble-Bed HTGR** (176,304 tris) | XDG 0.14.1 (Embree 4) | 316.5 / 620.2 | **39.8 / 18.9** | 83.9 | 0 | MOAB + Embree 4.4 |
| **Pebble-Bed HTGR** (176,304 tris) | AetherMC (Default Faceted) | 152.6 / 221.1 | **64.7 / 54.9** | 114.6 | 0 | **2.61x** 1T / **2.42x** 16T INF vs DD, Parity `0/200000`, Torture `0/20000` |
| **Pebble-Bed HTGR** (176,304 tris) | AetherMC (Opt-in ASD) | 157.8 / 227.4 | **64.1 / 54.4** | 115.0 | 0 | `0` analytic vols (pure freeform Q8) |
| **Twisted W7-X Stellarator** (96,024 tris) | MOAB DAGMC | 4280.0 / 7678.1 | **0.8 / 0.5** | 16.4 | 0 | Legacy OBBTree |
| **Twisted W7-X Stellarator** (96,024 tris) | Double-Down (Embree 4) | 1083.6 / 1689.3 | **12.5 / 9.1** | 50.6 | 0 | Embree 4.4 baseline |
| **Twisted W7-X Stellarator** (96,024 tris) | XDG 0.14.1 (Embree 4) | 1178.8 / 1964.4 | **9.4 / 4.8** | 41.4 | 0 | MOAB + Embree 4.4 |
| **Twisted W7-X Stellarator** (96,024 tris) | AetherMC (Default Faceted) | 335.4 / 491.6 | **28.7 / 20.4** | 38.3 | 0 | **3.44x** 1T / **2.25x** 16T INF vs DD, Parity `0/200000`, Torture `0/20000` |
| **Twisted W7-X Stellarator** (96,024 tris) | AetherMC (Opt-in ASD) | 323.4 / 496.9 | **43.1 / 19.2** | 38.3 | 0 | `0` analytic vols (pure freeform Q8) |

## 2. Full-Transport OpenMC (ENDF/B-VIII.0, CAD & CSG)
All runs executed with OpenMC **16 threads**, RNG seed `12345`, **median of 3 runs**, and **0 lost particles**.

![OpenMC Transport Throughput](assets/openmc_transport_comparison.png)

| Reactor Benchmark | Engine | Active Rate (p/s) | Sim Time (s) | Speedup vs MOAB / DD | Physics Result (`k_eff` or `TBR`) | Lost |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **PWR 7x7 Assembly** | MOAB DAGMC | **16,934** | 5.91 | 1.00x / 0.14x | k_eff = `0.49116 +/- 0.00334` | 0 |
| **PWR 7x7 Assembly** | Double-Down (Embree 4) | **125,383** | 0.76 | 7.40x / 1.00x | k_eff = `0.49116 +/- 0.00334` | 0 |
| **PWR 7x7 Assembly** | AetherMC (Default Faceted) | **205,027** | 0.47 | 12.11x / 1.64x | k_eff = `0.49116 +/- 0.00334` | 0 |
| **PWR 7x7 Assembly** | AetherMC (Opt-in ASD) | **248,695** | 0.43 | 14.69x / 1.98x | k_eff = `0.48089 +/- 0.00250` | 0 |
| **PWR 7x7 Assembly** | Native OpenMC CSG | **76,240** | 1.31 | 4.50x / 0.61x | k_eff = `0.48089 +/- 0.00250` | 0 |
| **ITER D-Torus Tokamak** | MOAB DAGMC | **3,409** | 14.67 | 1.00x / 0.09x | TBR = `0.48343 +/- 0.00362` | 0 |
| **ITER D-Torus Tokamak** | Double-Down (Embree 4) | **38,480** | 1.30 | 11.29x / 1.00x | TBR = `0.48343 +/- 0.00362` | 0 |
| **ITER D-Torus Tokamak** | AetherMC (Default Faceted) | **64,917** | 0.77 | 19.04x / 1.69x | TBR = `0.48343 +/- 0.00362` | 0 |
| **ITER D-Torus Tokamak** | AetherMC (Opt-in ASD) | **78,940** | 0.63 | 23.16x / 2.05x | TBR = `0.48047 +/- 0.00278` | 0 |
| **Pebble-Bed HTGR** | MOAB DAGMC | **45,114** | 2.17 | 1.00x / 0.15x | k_eff = `0.14988 +/- 0.00083` | 0 |
| **Pebble-Bed HTGR** | Double-Down (Embree 4) | **297,952** | 0.33 | 6.60x / 1.00x | k_eff = `0.14988 +/- 0.00083` | 0 |
| **Pebble-Bed HTGR** | AetherMC (Default Faceted) | **419,930** | 0.23 | 9.31x / 1.41x | k_eff = `0.14988 +/- 0.00083` | 0 |
| **Pebble-Bed HTGR** | AetherMC (Opt-in ASD) | **839,345** | 0.12 | 18.61x / 2.82x | k_eff = `0.14988 +/- 0.00083` | 0 |
| **Twisted W7-X Stellarator** | MOAB DAGMC | **2,931** | 17.06 | 1.00x / 0.08x | TBR = `0.27288 +/- 0.00116` | 0 |
| **Twisted W7-X Stellarator** | Double-Down (Embree 4) | **37,723** | 1.33 | 12.87x / 1.00x | TBR = `0.27288 +/- 0.00116` | 0 |
| **Twisted W7-X Stellarator** | AetherMC (Default Faceted) | **78,410** | 0.64 | 26.75x / 2.08x | TBR = `0.27288 +/- 0.00116` | 0 |
| **Twisted W7-X Stellarator** | AetherMC (Opt-in ASD) | **77,458** | 0.65 | 26.43x / 2.05x | TBR = `0.27288 +/- 0.00116` | 0 |
| **OpenMC Reflective CAD** | MOAB DAGMC | **43,063** | 2.29 | 1.00x / 0.20x | k_eff = `1.38863 +/- 0.00419` | 0 |
| **OpenMC Reflective CAD** | Double-Down (Embree 4) | **213,871** | 0.47 | 4.97x / 1.00x | k_eff = `1.38863 +/- 0.00419` | 0 |
| **OpenMC Reflective CAD** | AetherMC (Default Faceted) | **415,890** | 0.24 | 9.66x / 1.94x | k_eff = `1.38863 +/- 0.00419` | 0 |
| **OpenMC Reflective CAD** | AetherMC (Opt-in ASD) | **360,965** | 0.27 | 8.38x / 1.69x | k_eff = `1.38863 +/- 0.00419` | 0 |

## 3. Unstructured Tetrahedral Mesh Tally Benchmark (`AetherMesh` vs MOAB vs XDG)
Same `.h5m` Tet4 meshes across **MOAB `UnstructuredMesh`**, **XDG `XDGMesh` (Embree 4)**, and **Zero-MOAB `AetherMesh`** (16 threads, `5,000` particles x `10` batches, scoring `flux` + `fission`), including a **non-convex hollow-cavity annular Tet4 mesh** (`r in [4, 10]`).

![AetherMesh Scaling Comparison](assets/aethermesh_tet_comparison.png)

| Tet4 Mesh Case | Estimator | Engine | Rate (p/s) | Init (s) | Pearson `r` | Flux Sum Rel. Err |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| **Box 6,000 tets (10^3 x 6)** | tracklength | MOAB UnstructuredMesh | **4,364** | 0.24 | `1.000000` | `0.00e+00` |
| **Box 6,000 tets (10^3 x 6)** | tracklength | XDG 0.14.1 XDGMesh (Embree 4) | **44,047** | 0.03 | `1.000000` | `0.00e+00` |
| **Box 6,000 tets (10^3 x 6)** | tracklength | AetherMesh (Zero-MOAB) | **122,932** | 0.01 | `1.000000` | `0.00e+00` |
| **Box 24,576 tets (16^3 x 6)** | tracklength | MOAB UnstructuredMesh | **2,721** | 1.15 | `1.000000` | `0.00e+00` |
| **Box 24,576 tets (16^3 x 6)** | tracklength | XDG 0.14.1 XDGMesh (Embree 4) | **31,460** | 0.10 | `1.000000` | `0.00e+00` |
| **Box 24,576 tets (16^3 x 6)** | tracklength | AetherMesh (Zero-MOAB) | **103,749** | 0.02 | `1.000000` | `0.00e+00` |
| **Box 82,944 tets (24^3 x 6)** | tracklength | MOAB UnstructuredMesh | **1,950** | 4.08 | `1.000000` | `0.00e+00` |
| **Box 82,944 tets (24^3 x 6)** | tracklength | XDG 0.14.1 XDGMesh (Embree 4) | **17,173** | 0.33 | `1.000000` | `0.00e+00` |
| **Box 82,944 tets (24^3 x 6)** | tracklength | AetherMesh (Zero-MOAB) | **67,839** | 0.06 | `1.000000` | `0.00e+00` |
| **Box 82,944 tets (24^3 x 6)** | collision | MOAB UnstructuredMesh | **36,738** | 4.12 | `1.000000` | `0.00e+00` |
| **Box 82,944 tets (24^3 x 6)** | collision | XDG 0.14.1 XDGMesh (Embree 4) | **96,441** | 0.33 | `1.000000` | `0.00e+00` |
| **Box 82,944 tets (24^3 x 6)** | collision | AetherMesh (Zero-MOAB) | **99,694** | 0.06 | `1.000000` | `0.00e+00` |
| **Hollow Annulus 9,216 tets** | tracklength | MOAB UnstructuredMesh | **13,458** | 0.54 | `1.000000` | `0.00e+00` |
| **Hollow Annulus 9,216 tets** | tracklength | XDG 0.14.1 XDGMesh (Embree 4) | **64,123** | 0.04 | `1.000000` | `5.44e-10` |
| **Hollow Annulus 9,216 tets** | tracklength | AetherMesh (Zero-MOAB) | **188,205** | 0.01 | `1.000000` | `5.39e-10` |

## 4. Fidelity, Safety Guards & Unit Verification
### Zero-MOAB STL -> `.amc` Bare U-235 Sphere vs Native OpenMC CSG
| Geometry Mode | `k_eff` +/- `std` | Difference vs Analytic CSG |
| :--- | :---: | :---: |
| Native OpenMC CSG (`openmc.Sphere`) | `1.114130 +/- 0.001840` | Reference (0.0 pcm) |
| AetherMC `.amc` (Default Faceted) | `1.108844 +/- 0.002348` | `-528.6 pcm` |
| AetherMC `.amc` (Opt-in ASD) | `1.114130 +/- 0.001840` | **`+0.0 pcm`** |

### Polygon Faceted Safety Checks (PR #9 Guard)
| Prism Test | ASD Flag | Analytic Distilled | Volume Rel. Error | Status |
| :--- | :---: | :---: | :---: | :---: |
| Hexagonal Prism (r=10, h=400) | `False` | `False` | `5.60e-16` | PASS |
| Hexagonal Prism (r=10, h=400) | `True` | `False` | `5.60e-16` | PASS |
| Octagonal Prism (r=10, h=60) | `False` | `False` | `2.14e-16` | PASS |
| Octagonal Prism (r=10, h=60) | `True` | `False` | `2.14e-16` | PASS |

### C++ Core & TetMesh Unit Suites
- `test_aethermc_core`: **PASS** (1 checks passed)
- `test_aethermc_tetmesh`: **PASS** (6 checks passed)

