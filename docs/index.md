# AetherMC Benchmarks & Verification

Reproducible benchmark suite comparing **AetherMC** and **AetherMesh** against **MOAB DAGMC**, **Double-Down (Embree 4.4)**, **XDG 0.14.1 (Embree 4.4 + MOAB)**, and **Native OpenMC CSG**.

## Key Capabilities Verified Here

1. **4-Way Standalone C++ CAD Ray Tracing (`suites/general_suite/src/bench_raytracing.cpp`)**  
   Evaluates MOAB DAGMC, Double-Down, XDG 0.14.1, AetherMC (Default Faceted `QuadPack8 + NC-BVH8 + CSDF`), and AetherMC (Opt-in ASD) across **PWR 7x7 Assembly**, **ITER D-Torus Tokamak**, **Pebble-Bed HTGR**, and a **5-Period Twisted W7-X Stellarator** (`0%` analytic surfaces distilled), including isolated process RSS, `200,000`-ray parity checks, and `20,000`-ray vertex/edge torture tests.
2. **Full-Transport OpenMC (ENDF/B-VIII.0, `suites/general_suite/src/bench_openmc.py`)**  
   End-to-end eigenvalue ($k_{\text{eff}}$) and 14.1 MeV D-T fusion (TBR) transport across all reactor CAD geometries, `refl/dagmc.h5m`, and Native CSG with **0 lost particles**.
3. **Unstructured Tetrahedral Mesh Tallies (`suites/general_suite/src/bench_tetmesh.py`)**  
   Compares MOAB `UnstructuredMesh`, XDG 0.14.1 `XDGMesh` (Embree 4), and Zero-MOAB `AetherMesh` across `6,000`–`82,944` Tet4 scaling meshes plus a **non-convex hollow-cavity annular cylinder Tet4 mesh**.
4. **Geometry Safety & Zero-MOAB Pipeline (`suites/general_suite/src/bench_verification.py`)**  
   Verifies binary STL $\to$ `.amc` vs Native CSG sphere ($k_{\text{eff}}$), PR #9 polygon-preserving safety guards on hexagonal/octagonal prisms, and upstream C++ unit tests.

## Pages

- [Benchmarks & Live Results](benchmarks.md)
- [Benchmark Methodology](methodology.md)
- [Suite Reproduction Guide](../suites/general_suite/README.md)
