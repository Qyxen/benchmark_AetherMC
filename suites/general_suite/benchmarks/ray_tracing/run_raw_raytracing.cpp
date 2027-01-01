// Reproducible C++ raw CAD ray-tracing benchmark (Section 1 of docs/benchmarks.md).
//
// Measures 1-thread and multi-thread finite-MFP & unbounded (INF) ray-fire throughput,
// build time, memory footprint, and zero-miss watertightness across .h5m reactor models in:
//   - Strict Faceted Mode (`enable_analytic_surfaces = false`, QuadPack8 + NC-BVH8)
//   - Full Mode (`enable_analytic_surfaces = true`, Aether-ASD + QuadPack8 + NC-BVH8)
//   - Optional XDG (Embree 4 + MOAB) side-by-side comparison when compiled with -DAETHERMC_BENCH_XDG
//
// Build from the general-suite root (default, zero MOAB / zero Embree / zero XDG):
//   AETHERMC_ROOT=/path/to/AetherMC
//   g++ -O3 -std=c++17 -march=native -fopenmp \
//     -I"$AETHERMC_ROOT/include" \
//     benchmarks/ray_tracing/run_raw_raytracing.cpp \
//     -L"$AETHERMC_ROOT/build" -laethermc \
//     -Wl,--allow-shlib-undefined -Wl,-rpath,"$AETHERMC_ROOT/build" -o build/run_raw_raytracing
//
// Build (with optional XDG + Embree 4 + MOAB comparison):
//   g++ -O3 -std=c++17 -march=native -fopenmp \
//     -DAETHERMC_BENCH_XDG -DXDG_EMBREE4 -DXDG_ENABLE_EMBREE -DXDG_ENABLE_MOAB \
//     -I"$AETHERMC_ROOT/include" -I"$XDG_PREFIX/include" -I"$EMBREE_PREFIX/include" -I"$MOAB_PREFIX/include" -I/usr/include/eigen3 \
//     benchmarks/ray_tracing/run_raw_raytracing.cpp \
//     -L"$AETHERMC_ROOT/build" -laethermc -L"$XDG_PREFIX/lib" -lxdg -L"$EMBREE_PREFIX/lib" -lembree4 -L"$MOAB_PREFIX/lib" -lMOAB \
//     -Wl,--allow-shlib-undefined -Wl,-rpath,"$AETHERMC_ROOT/build:$XDG_PREFIX/lib:$EMBREE_PREFIX/lib:$MOAB_PREFIX/lib" \
//     -o build/run_raw_raytracing_xdg
//
// Run:
//   ./build/run_raw_raytracing models/generated/fission/pwr_assembly.h5m 1.5
//   ./build/run_raw_raytracing models/generated/tokamak/tokamak_blanket.h5m 12.0
//   ./build/run_raw_raytracing models/generated/fission/pebble_bed.h5m 8.0

#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

#include "aethermc/aethermc.hpp"

#ifdef AETHERMC_BENCH_XDG
#include "xdg/xdg.h"
#endif

struct SampledRays {
  std::vector<double> pts;
  std::vector<double> dirs;
  std::vector<double> maxd_fin;
  std::vector<double> maxd_inf;
  std::vector<int32_t> vols;
};

static SampledRays sample_interior_rays(const aethermc::Engine& eng, double mfp, int n_rays) {
  double gmin[3] = {1e30, 1e30, 1e30};
  double gmax[3] = {-1e30, -1e30, -1e30};
  for (int v = 0; v < eng.num_volumes(); ++v) {
    const auto& vd = eng.volume(v);
    if (vd.is_implicit_complement || vd.is_graveyard || (vd.num_tris == 0 && !vd.has_analytic)) {
      continue;
    }
    for (int a = 0; a < 3; ++a) {
      gmin[a] = std::min(gmin[a], vd.bbox_min[a]);
      gmax[a] = std::max(gmax[a], vd.bbox_max[a]);
    }
  }

  std::mt19937_64 rng(777);
  std::uniform_real_distribution<double> ux(gmin[0], gmax[0]);
  std::uniform_real_distribution<double> uy(gmin[1], gmax[1]);
  std::uniform_real_distribution<double> uz(gmin[2], gmax[2]);
  std::uniform_real_distribution<double> umu(-1.0, 1.0);
  std::uniform_real_distribution<double> uphi(0.0, 6.283185307179586);
  std::exponential_distribution<double> expd(1.0 / mfp);

  std::vector<double> pts(n_rays * 3), dirs(n_rays * 3), maxd_fin(n_rays);
  std::vector<int32_t> vols(n_rays);
  for (int i = 0; i < n_rays; ++i) {
    pts[3 * i + 0] = ux(rng);
    pts[3 * i + 1] = uy(rng);
    pts[3 * i + 2] = uz(rng);
    double mu = umu(rng);
    double ph = uphi(rng);
    double s = std::sqrt(std::max(0.0, 1.0 - mu * mu));
    dirs[3 * i + 0] = s * std::cos(ph);
    dirs[3 * i + 1] = s * std::sin(ph);
    dirs[3 * i + 2] = mu;
    maxd_fin[i] = expd(rng);
  }
  eng.find_volume_batch(n_rays, pts.data(), dirs.data(), vols.data());

  SampledRays out;
  for (int i = 0; i < n_rays; ++i) {
    if (vols[i] >= 0 && !eng.volume(vols[i]).is_graveyard) {
      out.vols.push_back(vols[i]);
      for (int a = 0; a < 3; ++a) {
        out.pts.push_back(pts[3 * i + a]);
        out.dirs.push_back(dirs[3 * i + a]);
      }
      out.maxd_fin.push_back(maxd_fin[i]);
      out.maxd_inf.push_back(1e300);
    }
  }
  return out;
}

static std::vector<double> run_aethermc_mode(
    const std::string& path, const SampledRays& rays, bool enable_asd, int max_threads) {
  aethermc::Config cfg;
  cfg.enable_analytic_surfaces = enable_asd;
  aethermc::Engine eng(cfg);
  if (!eng.load_and_build(path)) {
    std::cerr << "ERROR: Failed to load " << path << "\n";
    std::exit(1);
  }

  const int64_t M = static_cast<int64_t>(rays.vols.size());
  std::vector<double> od(M);
  std::vector<int32_t> os(M), on(M);

  // 1 Thread
  omp_set_num_threads(1);
  eng.ray_fire_batch(M, rays.vols.data(), rays.pts.data(), rays.dirs.data(), rays.maxd_fin.data(), od.data(), os.data(), on.data());
  auto t0 = std::chrono::high_resolution_clock::now();
  eng.ray_fire_batch(M, rays.vols.data(), rays.pts.data(), rays.dirs.data(), rays.maxd_fin.data(), od.data(), os.data(), on.data());
  double ns1_fin = std::chrono::duration<double, std::nano>(std::chrono::high_resolution_clock::now() - t0).count() / M;

  t0 = std::chrono::high_resolution_clock::now();
  eng.ray_fire_batch(M, rays.vols.data(), rays.pts.data(), rays.dirs.data(), rays.maxd_inf.data(), od.data(), os.data(), on.data());
  double ns1_inf = std::chrono::duration<double, std::nano>(std::chrono::high_resolution_clock::now() - t0).count() / M;
  int64_t misses = 0;
  for (int64_t i = 0; i < M; ++i) {
    if (os[i] < 0) misses++;
  }
  std::vector<double> inf_dists = od;

  // Multi-thread
  omp_set_num_threads(max_threads);
  eng.ray_fire_batch(M, rays.vols.data(), rays.pts.data(), rays.dirs.data(), rays.maxd_fin.data(), od.data(), os.data(), on.data());
  t0 = std::chrono::high_resolution_clock::now();
  for (int r = 0; r < 5; ++r) {
    eng.ray_fire_batch(M, rays.vols.data(), rays.pts.data(), rays.dirs.data(), rays.maxd_fin.data(), od.data(), os.data(), on.data());
  }
  double mr_fin = (5.0 * M) / std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count() / 1e6;

  t0 = std::chrono::high_resolution_clock::now();
  for (int r = 0; r < 5; ++r) {
    eng.ray_fire_batch(M, rays.vols.data(), rays.pts.data(), rays.dirs.data(), rays.maxd_inf.data(), od.data(), os.data(), on.data());
  }
  double mr_inf = (5.0 * M) / std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count() / 1e6;

  const auto& st = eng.stats();
  std::cout << std::fixed << std::setprecision(1)
            << "  " << (enable_asd ? "AetherMC Full (ASD)   " : "AetherMC Faceted (Q8) ")
            << " | 1T fin=" << std::setw(5) << ns1_fin << " ns"
            << " | 1T INF=" << std::setw(5) << ns1_inf << " ns"
            << " | " << max_threads << "T fin=" << std::setw(5) << mr_fin << " Mray/s"
            << " | " << max_threads << "T INF=" << std::setw(5) << mr_inf << " Mray/s"
            << " | build=" << std::setw(5) << st.build_time_total_ms << " ms"
            << " | mem=" << std::setw(5) << (st.memory_bytes / (1024.0 * 1024.0)) << " MB"
            << " | miss=" << misses << "\n";
  return inf_dists;
}

#ifdef AETHERMC_BENCH_XDG
static void run_xdg_mode(
    const std::string& path, const SampledRays& rays, const std::vector<double>& ref_fac_inf, int max_threads) {
  auto t0 = std::chrono::high_resolution_clock::now();
  auto x = xdg::XDG::create(xdg::MeshLibrary::MOAB, xdg::RTLibrary::EMBREE);
  x->mesh_manager()->load_file(path);
  x->mesh_manager()->init();
  x->mesh_manager()->parse_metadata();
  x->prepare_raytracer();
  double build_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t0).count();

  const int64_t M = static_cast<int64_t>(rays.vols.size());
  std::vector<xdg::MeshID> xvols(M, xdg::ID_NONE);
  omp_set_num_threads(max_threads);
  #pragma omp parallel for schedule(static)
  for (int64_t i = 0; i < M; ++i) {
    xvols[i] = x->find_volume(
        {rays.pts[3 * i + 0], rays.pts[3 * i + 1], rays.pts[3 * i + 2]},
        {rays.dirs[3 * i + 0], rays.dirs[3 * i + 1], rays.dirs[3 * i + 2]});
  }

  std::vector<double> xd(M);
  omp_set_num_threads(1);
  for (int64_t i = 0; i < M; ++i) {
    if (xvols[i] == xdg::ID_NONE) continue;
    xd[i] = x->ray_fire(xvols[i], {rays.pts[3 * i + 0], rays.pts[3 * i + 1], rays.pts[3 * i + 2]},
                        {rays.dirs[3 * i + 0], rays.dirs[3 * i + 1], rays.dirs[3 * i + 2]}, rays.maxd_fin[i]).first;
  }
  t0 = std::chrono::high_resolution_clock::now();
  for (int64_t i = 0; i < M; ++i) {
    if (xvols[i] == xdg::ID_NONE) continue;
    xd[i] = x->ray_fire(xvols[i], {rays.pts[3 * i + 0], rays.pts[3 * i + 1], rays.pts[3 * i + 2]},
                        {rays.dirs[3 * i + 0], rays.dirs[3 * i + 1], rays.dirs[3 * i + 2]}, rays.maxd_fin[i]).first;
  }
  double ns1_fin = std::chrono::duration<double, std::nano>(std::chrono::high_resolution_clock::now() - t0).count() / M;

  t0 = std::chrono::high_resolution_clock::now();
  for (int64_t i = 0; i < M; ++i) {
    if (xvols[i] == xdg::ID_NONE) continue;
    xd[i] = x->ray_fire(xvols[i], {rays.pts[3 * i + 0], rays.pts[3 * i + 1], rays.pts[3 * i + 2]},
                        {rays.dirs[3 * i + 0], rays.dirs[3 * i + 1], rays.dirs[3 * i + 2]}, xdg::INFTY).first;
  }
  double ns1_inf = std::chrono::duration<double, std::nano>(std::chrono::high_resolution_clock::now() - t0).count() / M;

  int64_t mismatches = 0;
  double max_rel = 0.0;
  for (int64_t i = 0; i < M; ++i) {
    if (xvols[i] == xdg::ID_NONE) continue;
    double err = std::abs(xd[i] - ref_fac_inf[i]) / std::max(1.0, std::abs(xd[i]));
    if (err > max_rel) max_rel = err;
    if (err > 1e-6) mismatches++;
  }

  omp_set_num_threads(max_threads);
  #pragma omp parallel for schedule(static)
  for (int64_t i = 0; i < M; ++i) {
    if (xvols[i] == xdg::ID_NONE) continue;
    xd[i] = x->ray_fire(xvols[i], {rays.pts[3 * i + 0], rays.pts[3 * i + 1], rays.pts[3 * i + 2]},
                        {rays.dirs[3 * i + 0], rays.dirs[3 * i + 1], rays.dirs[3 * i + 2]}, rays.maxd_fin[i]).first;
  }
  t0 = std::chrono::high_resolution_clock::now();
  for (int r = 0; r < 4; ++r) {
    #pragma omp parallel for schedule(static)
    for (int64_t i = 0; i < M; ++i) {
      if (xvols[i] == xdg::ID_NONE) continue;
      xd[i] = x->ray_fire(xvols[i], {rays.pts[3 * i + 0], rays.pts[3 * i + 1], rays.pts[3 * i + 2]},
                          {rays.dirs[3 * i + 0], rays.dirs[3 * i + 1], rays.dirs[3 * i + 2]}, rays.maxd_fin[i]).first;
    }
  }
  double mr_fin = (4.0 * M) / std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count() / 1e6;

  t0 = std::chrono::high_resolution_clock::now();
  for (int r = 0; r < 4; ++r) {
    #pragma omp parallel for schedule(static)
    for (int64_t i = 0; i < M; ++i) {
      if (xvols[i] == xdg::ID_NONE) continue;
      xd[i] = x->ray_fire(xvols[i], {rays.pts[3 * i + 0], rays.pts[3 * i + 1], rays.pts[3 * i + 2]},
                          {rays.dirs[3 * i + 0], rays.dirs[3 * i + 1], rays.dirs[3 * i + 2]}, xdg::INFTY).first;
    }
  }
  double mr_inf = (4.0 * M) / std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count() / 1e6;

  std::cout << std::fixed << std::setprecision(1)
            << "  XDG (Embree 4 + MOAB) "
            << " | 1T fin=" << std::setw(5) << ns1_fin << " ns"
            << " | 1T INF=" << std::setw(5) << ns1_inf << " ns"
            << " | " << max_threads << "T fin=" << std::setw(5) << mr_fin << " Mray/s"
            << " | " << max_threads << "T INF=" << std::setw(5) << mr_inf << " Mray/s"
            << " | build=" << std::setw(5) << build_ms << " ms\n"
            << "  Parity (AetherMC Faceted vs XDG): mismatches=" << mismatches
            << "/" << M << ", max_rel_err=" << std::scientific << max_rel << std::fixed << "\n";
}
#endif

int main(int argc, char** argv) {
  if (argc < 3) {
    std::cerr << "Usage: " << argv[0] << " <model.h5m> <mfp_cm> [n_rays=250000]\n";
    return 1;
  }
  std::string path = argv[1];
  double mfp = std::stod(argv[2]);
  int n_rays = (argc >= 4) ? std::stoi(argv[3]) : 250000;
  const int max_threads = omp_get_max_threads();

  aethermc::Config cfg;
  cfg.enable_analytic_surfaces = false;
  aethermc::Engine sampler(cfg);
  if (!sampler.load_and_build(path)) {
    std::cerr << "ERROR: Failed to load " << path << "\n";
    return 1;
  }
  SampledRays rays = sample_interior_rays(sampler, mfp, n_rays);

  std::cout << "=== " << path << " (MFP=" << mfp << " cm, N=" << rays.vols.size() << ") ===\n";
  auto fac_inf = run_aethermc_mode(path, rays, false, max_threads);
  run_aethermc_mode(path, rays, true, max_threads);
#ifdef AETHERMC_BENCH_XDG
  run_xdg_mode(path, rays, fac_inf, max_threads);
#endif
  return 0;
}
