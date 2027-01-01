# Raw Ray-Tracing Results — 2027-01-01

## Summary

The raw CAD ray-tracing benchmark was run for 250,000 rays on each available
reactor model. Both faceted and full AetherMC modes were measured. Most cases reported zero misses; **full ASD on the tokamak reported 4 misses**.
The reported count is preserved below, but a follow-up traced all four to
invalid benchmark starts: each origin was assigned a faceted-mode volume ID
that ASD classified as an adjacent volume. These are not confirmed missed
intersections from ASD-valid starts. The harness needs to classify/filter
starts consistently and the raw benchmark must be rerun before making a
zero-miss claim.

These are single-run timings from one machine. They are observations, not
statistical performance claims or cross-platform comparisons.

## Measurements

| Model | Mode | 1T finite (ns/ray) | 1T INF (ns/ray) | 16T finite (Mray/s) | 16T INF (Mray/s) | Build (ms) | Memory (MiB) | Misses |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| PWR 7x7 | Faceted (Q8) | 128.1 | 162.6 | 24.9 | 22.5 | 75.2 | 11.8 | 0 |
| PWR 7x7 | Full (ASD) | 113.3 | 114.6 | 26.7 | 57.8 | 44.3 | 3.2 | 0 |
| Tokamak blanket | Faceted (Q8) | 104.1 | 396.8 | 36.7 | 18.2 | 156.4 | 30.1 | 0 |
| Tokamak blanket | Full (ASD) | 92.9 | 241.7 | 98.1 | 39.9 | 284.7 | 5.2 | **4** |
| Pebble-bed HTGR | Faceted (Q8) | 175.4 | 289.2 | 66.6 | 40.2 | 277.9 | 49.3 | 0 |
| Pebble-bed HTGR | Full (ASD) | 150.6 | 213.1 | 54.5 | 44.3 | 264.9 | 48.9 | 0 |

`INF` means an unbounded ray query. Finite queries use the mean free paths
listed below. Values and formatting are taken from the benchmark executable's
output.

| Model | Input path used | MFP |
|---|---|---:|
| PWR 7x7 | `AetherMC/bench_models/pwr_assembly.h5m` | 1.5 cm |
| Tokamak blanket | `AetherMC/bench_models/tokamak_blanket.h5m` | 12.0 cm |
| Pebble-bed HTGR | `AetherMC/bench_models/pebble_bed.h5m` | 8.0 cm |

The models were inputs from the separate AetherMC checkout; they are not
checked into this benchmark repository.

## Run environment

- Date: 2027-01-01 (local time, UTC+06:00)
- CPU: AMD Ryzen 7 8745H with Radeon 780M Graphics; 16 logical CPUs
- OS: Linux x86_64, kernel `7.0.0-56-generic`
- Compiler: g++ 15.2.0
- Build flags: `-O3 -std=c++17 -march=native -fopenmp`
- OpenMP threads: 16
- AetherMC source revision: `72dc08b`
- AetherMC C++ library: rebuilt from that checkout before the reported run
- Ray sample RNG: `std::mt19937_64`, seed `777`

The same tokamak input and fixed sample seed were run twice during investigation;
both runs reported 4 misses in full ASD mode. Timing varied between runs, as
expected for an uncontrolled single-machine measurement. The table uses the
post-rebuild run.

Input SHA-256:

```text
pwr_assembly.h5m     84362747ce1ba5a1ba11a2dd6b064354b5e91e4ac21d6889f010c2e2c75662b6
tokamak_blanket.h5m  86724db6fb974d0fcfe49710e648e2d22494ae4a9478904c5cda3bb8e44827a6
pebble_bed.h5m       291b10edba0d7cac43defb7ba82d50b2a756ca26d94988ba567c81e7d13549ea
```

## Not run

OpenMC transport, the tetmesh tally workload, and MOAB/Double-Down/XDG
comparisons are not included. No `OPENMC_CROSS_SECTIONS` path or
`cross_sections.xml` was available in the environment, so physics benchmark
results could not be generated. These sections should be added only after
running their prescribed workflows with nuclear data and baseline binaries.
