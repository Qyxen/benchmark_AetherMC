# AetherMC Benchmark Documentation

This documentation describes the benchmark suite organization, reproduction
process, and results actually measured in this checkout.

## Contents

- [Full benchmark guide](benchmarks.md): all four benchmark sections, published
  comparison data with provenance, local results, and reproduction commands.
- [Benchmark methodology](methodology.md): workloads, metrics, inputs, and
  reproduction guidance.
- [Raw ray-tracing results (2027-01-01)](results/2027-01-01-raw-ray-tracing.md):
  measured AetherMC faceted and ASD results for the PWR, tokamak, and pebble-bed
  models.

The recorded ray-tracing run is a local, single-run measurement, not a
cross-platform performance claim. OpenMC transport and tetrahedral mesh
results in the guide are explicitly labeled as previously published reference
data; those workloads have not yet been rerun in this project because nuclear
cross-section data was not configured.
