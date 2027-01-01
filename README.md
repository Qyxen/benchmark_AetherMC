# AetherMC Benchmarks

This repository contains reproducible benchmark suites for AetherMC. Suites are
grouped by purpose or reactor topic so new reactor models and studies can be
added without mixing their inputs and results.

## Suites

| Suite | Scope |
| --- | --- |
| [`general_suite`](suites/general_suite/README.md) | Existing cross-reactor ray-tracing, OpenMC transport, and tetrahedral-mesh benchmarks. |

Topic-focused suites can be added under `suites/` as they are developed, for
example `tokamak/` and `fission/`.

## Layout

```text
benchmark_AetherMC/
├── suites/
│   └── general_suite/
│       ├── benchmarks/
│       │   ├── ray_tracing/
│       │   ├── transport/
│       │   └── tetmesh/
│       ├── models/
│       │   ├── generators/
│       │   └── generated/
│       │       ├── fission/
│       │       └── tokamak/
│       ├── scripts/
│       ├── build/       # generated build artifacts
│       └── results/     # generated benchmark outputs
└── README.md
```

Generated models, build products, and results are kept with their suite rather
than in the AetherMC source repository.
