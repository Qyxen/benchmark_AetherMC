# Benchmark Methodology

This benchmark suite is designed to avoid common apples-to-oranges benchmarking pitfalls when evaluating Monte Carlo CAD and mesh tracking engines.

## 1. Independent Volume Resolution per Engine
Previous ad-hoc harnesses sampled points inside one engine and passed integer volume indices into another, producing spurious misses along faceted-vs-analytic boundaries. In `src/bench_raytracing.cpp`, **every engine resolves its own starting volume independently** via its native containment query (`Engine::find_volume`, `double_down::RayTracingInterface::find_volume`, `xdg::XDG::find_volume`, `moab::GeomQueryTool::find_volume`) using identical `(x, y, z, u, v, w)` ray pools.

## 2. Both Default Faceted and Opt-in ASD Modes Evaluated
Starting in AetherMC PR #9, `enable_analytic_surfaces` defaults to **`false`** (`AETHERMC_ANALYTIC=0`) so faceted CAD polygons—such as hexagonal/octagonal fuel assemblies—are never silently approximated by cylinders. Every CAD benchmark reports **both** configurations separately alongside Embree 4 baselines, plus a **5-period twisted W7-X Stellarator** (`stellarator_blanket.h5m`) where **0%** of surfaces are analytic even with opt-in ASD enabled.

## 3. Finite Collision-Limited vs Unbounded (`INF`) Queries
Real Monte Carlo neutral-particle transport samples a collision distance $d_c = -\ln(\xi)/\Sigma_t$ and queries surfaces only up to `max_dist = d_c`. We report **both** realistic collision-limited queries (testing CSDF / inscribed safe-shape short-circuiting) and strict unbounded `INF` queries (testing raw `QuadPack8 + NC-BVH8` traversal with CSDF short-circuiting bypassed). For every ray short-circuited by CSDF, we explicitly verify that the exact `INF` hit exceeds `max_dist` (`0` false positives).

## 4. Isolated Memory Measurements
Measuring RSS deltas inside a single process conflates heap fragmentation across sequential engine loads. `bench_raytracing --rss-worker` launches a clean child process per `(model, engine)`, warms up the OpenMP thread pool before baseline sampling, loads only the target engine on one geometry, and reports steady-state `VmRSS` delta (`MiB`). OpenMC runs measure process peak RSS via `/usr/bin/time -v`.

## 5. Statistical Medians & Pinned Threads
All ray-tracing, OpenMC transport, and TetMesh benchmarks run `--repeats 3` (configurable) with pinned OpenMP threads (`OMP_PROC_BIND=close`), reporting the **median** timing and checking statistical agreement ($z$-score and Pearson $r$) plus `0` lost particles.
