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

[Full benchmark guide](docs/benchmarks.md) · [Documentation index](docs/index.md)

Successful section runs update the guide automatically using the persisted
[latest-results data](docs/results/latest_benchmarks.json).

## Layout

```text
benchmark_AetherMC/
├── docs/
│   ├── benchmarks.md
│   └── results/
│       ├── latest_benchmarks.json
│       └── 2027-01-01-raw-ray-tracing.md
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

Generated models and build products stay with their suite; benchmark reports
and result data stay in this repository. AetherMC has no dependency on this
benchmark project.
