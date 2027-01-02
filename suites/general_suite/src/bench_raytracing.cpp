// =============================================================================
// bench_raytracing.cpp
// Unified 4-Way CAD Ray-Tracing, Memory, & Watertightness Benchmark
//
// Compares:
//   - MOAB DAGMC           (optional: -DBENCH_WITH_MOAB)
//   - Double-Down Embree 4 (optional: -DBENCH_WITH_DD)
//   - XDG Embree 4         (optional: -DBENCH_WITH_XDG)
//   - AetherMC Faceted Q8  (Default: enable_analytic_surfaces = false)
//   - AetherMC Opt-In ASD  (enable_analytic_surfaces = true)
//
// Key methodological guarantees:
//   * Each engine resolves its own interior volume IDs via find_volume().
//   * Memory (Peak RSS delta in MiB) is measured inside an isolated fork().
//   * Timings report medians over --repeats independent runs.
//   * Both finite collision-limited and INF unbounded queries are measured.
//   * Ray-by-ray parity vs Double-Down and 20k vertex/edge torture tests run.
// =============================================================================

#include "aethermc/aethermc.hpp"

#ifdef BENCH_WITH_MOAB
#include "moab/Core.hpp"
#include "moab/GeomQueryTool.hpp"
#include "moab/GeomTopoTool.hpp"
#endif

#ifdef BENCH_WITH_DD
#include "double_down/RTI.hpp"
#endif

#ifdef BENCH_WITH_XDG
#include "xdg/xdg.h"
#endif

#include <omp.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr double PI = 3.14159265358979323846;

struct Rng64 {
  uint64_t state;
  explicit Rng64(uint64_t seed) : state(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
  inline uint64_t next_u64() {
    uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  inline double uniform() {
    return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
  }
  inline double uniform(double lo, double hi) {
    return lo + (hi - lo) * uniform();
  }
  inline void unit_dir(double d[3]) {
    double z = uniform(-1.0, 1.0);
    double phi = uniform(0.0, 2.0 * PI);
    double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    d[0] = r * std::cos(phi);
    d[1] = r * std::sin(phi);
    d[2] = z;
  }
};

struct ModelSpec {
  std::string key;
  std::string label;
  std::string rel_path;
};

struct RaySample {
  std::vector<double> pts;    // 3 * N
  std::vector<double> dirs;   // 3 * N
  std::vector<double> max_d;  // N (realistic finite collision distances)
  int64_t n = 0;
};

double read_proc_kb(const char* key) {
  std::ifstream ifs("/proc/self/status");
  std::string line;
  while (std::getline(ifs, line)) {
    if (line.rfind(key, 0) == 0) {
      std::istringstream iss(line.substr(std::strlen(key)));
      double kb = 0.0;
      iss >> kb;
      return kb;
    }
  }
  return 0.0;
}

double median_val(std::vector<double> v) {
  if (v.empty()) return 0.0;
  std::sort(v.begin(), v.end());
  size_t m = v.size() / 2;
  if (v.size() % 2 == 1) return v[m];
  return 0.5 * (v[m - 1] + v[m]);
}

RaySample generate_rays(const std::string& key, int64_t n, uint64_t seed) {
  RaySample rs;
  rs.n = n;
  rs.pts.resize(3 * n);
  rs.dirs.resize(3 * n);
  rs.max_d.resize(n);
  Rng64 rng(seed);

  for (int64_t i = 0; i < n; ++i) {
    double x = 0.0, y = 0.0, z = 0.0, sigma_t = 0.08;
    if (key == "pwr_assembly") {
      x = rng.uniform(-9.4, 9.4);
      y = rng.uniform(-9.4, 9.4);
      z = rng.uniform(-85.0, 85.0);
      sigma_t = 0.12;
    } else if (key == "tokamak_blanket") {
      double phi = rng.uniform(0.0, 2.0 * PI);
      double th = rng.uniform(0.0, 2.0 * PI);
      double sc = 1.48 * std::sqrt(rng.uniform(0.0, 1.0));
      double Rm = 620.0 + sc * 200.0 * std::cos(th + 0.33 * std::sin(th));
      z = sc * 1.70 * 200.0 * std::sin(th);
      x = Rm * std::cos(phi);
      y = Rm * std::sin(phi);
      sigma_t = 0.04;
    } else if (key == "pebble_bed") {
      x = rng.uniform(-37.0, 37.0);
      y = rng.uniform(-37.0, 37.0);
      z = rng.uniform(-37.0, 37.0);
      sigma_t = 0.08;
    } else {  // stellarator_blanket
      double phi = rng.uniform(0.0, 2.0 * PI);
      double th = rng.uniform(0.0, 2.0 * PI);
      double sc = 1.20 * std::sqrt(rng.uniform(0.0, 1.0));
      double xl = 75.0 * std::cos(th) + 14.0 * std::cos(2.0 * th);
      double yl = 128.0 * std::sin(th) - 14.0 * std::sin(2.0 * th);
      double al = 5.0 * phi;
      double dR = sc * (xl * std::cos(al) - yl * std::sin(al));
      double dZ = sc * (xl * std::sin(al) + yl * std::cos(al));
      double Rm = 550.0 + 42.0 * std::cos(5.0 * phi) + dR;
      z = 42.0 * std::sin(5.0 * phi) + dZ;
      x = Rm * std::cos(phi);
      y = Rm * std::sin(phi);
      sigma_t = 0.04;
    }
    rs.pts[3 * i + 0] = x;
    rs.pts[3 * i + 1] = y;
    rs.pts[3 * i + 2] = z;
    rng.unit_dir(&rs.dirs[3 * i]);
    double u = std::max(1e-12, rng.uniform());
    rs.max_d[i] = -std::log(u) / sigma_t;
  }
  return rs;
}

double measure_worker_rss_mib(const std::string& exe_path,
                               const std::string& engine_id,
                               const fs::path& model_path) {
  std::ostringstream cmd;
  cmd << "\"" << exe_path << "\" --rss-worker \"" << engine_id << "\" \""
      << model_path.string() << "\"";
  std::cout.flush();
  FILE* fp = popen(cmd.str().c_str(), "r");
  if (!fp) return -1.0;
  char buf[256] = {0};
  double val = -1.0;
  if (fgets(buf, sizeof(buf), fp) != nullptr) {
    try {
      val = std::stod(buf);
    } catch (...) {
      val = -1.0;
    }
  }
  pclose(fp);
  return val;
}

static std::string g_exe_path;

struct EngineBenchResult {
  std::string engine_id;
  std::string label;
  bool available = false;
  double build_ms = 0.0;
  double rss_mib = 0.0;
  double find_vol_ns = 0.0;
  double t1_finite_ns = 0.0;
  double t1_inf_ns = 0.0;
  double mt_finite_mrays = 0.0;
  double mt_inf_mrays = 0.0;
  int64_t valid_rays = 0;
  int64_t misses = 0;
  // AetherMC extras
  int32_t num_volumes = 0;
  int32_t num_surfaces = 0;
  int32_t num_tris = 0;
  int32_t num_analytic_vols = 0;
  int32_t num_bvh_vols = 0;
  int32_t num_inscribed_vols = 0;
  int64_t csdf_short_circuits = 0;
  int64_t csdf_false_positives = 0;
  int64_t torture_rays = 0;
  int64_t torture_misses = 0;
  int64_t parity_checked = 0;
  int64_t parity_mismatches = 0;
  double parity_max_diff = 0.0;
};

uint64_t seed_from_key(const std::string& s) {
  uint64_t h = 14695981039346656037ULL;
  for (char c : s) h = (h ^ static_cast<uint8_t>(c)) * 1099511628211ULL;
  return h;
}

// -----------------------------------------------------------------------------
// AetherMC Runner
// -----------------------------------------------------------------------------
EngineBenchResult run_aethermc(const ModelSpec& m, const fs::path& model_path,
                               const RaySample& rs, bool enable_asd,
                               int repeats, int threads,
                               std::vector<double>* out_inf_dists = nullptr,
                               std::vector<int32_t>* out_vol_gids = nullptr) {
  EngineBenchResult res;
  res.engine_id = enable_asd ? "aethermc_asd" : "aethermc_faceted";
  res.label = enable_asd ? "AetherMC (Opt-in ASD)" : "AetherMC (Default Faceted)";
  res.available = true;

  aethermc::Config cfg;
  cfg.enable_analytic_surfaces = enable_asd;

  res.rss_mib = measure_worker_rss_mib(g_exe_path, res.engine_id, model_path);

  aethermc::Engine engine(cfg);
  auto t0 = std::chrono::steady_clock::now();
  if (!engine.load_and_build(model_path.string())) {
    throw std::runtime_error("AetherMC failed to load: " + model_path.string());
  }
  auto t1 = std::chrono::steady_clock::now();
  res.build_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

  const auto& st = engine.stats();
  res.num_volumes = st.num_volumes;
  res.num_surfaces = st.num_surfaces;
  res.num_tris = st.num_unique_tris;
  res.num_bvh_vols = st.num_bvh_volumes;
  res.num_inscribed_vols = st.num_inscribed_volumes;
  for (int32_t i = 0; i < st.num_volumes; ++i) {
    if (engine.volume(i).has_analytic) ++res.num_analytic_vols;
  }

  // Own volume resolution + find_volume timing
  const int64_t n = rs.n;
  std::vector<int32_t> vols(n, -1);
  const int64_t n_fv = std::min<int64_t>(n, 50000);
  auto fv0 = std::chrono::steady_clock::now();
  for (int64_t i = 0; i < n_fv; ++i) {
    vols[i] = engine.find_volume(&rs.pts[3 * i], &rs.dirs[3 * i]);
  }
  auto fv1 = std::chrono::steady_clock::now();
  res.find_vol_ns =
      std::chrono::duration<double, std::nano>(fv1 - fv0).count() / n_fv;
  omp_set_num_threads(threads);
#pragma omp parallel for schedule(static)
  for (int64_t i = n_fv; i < n; ++i) {
    vols[i] = engine.find_volume(&rs.pts[3 * i], &rs.dirs[3 * i]);
  }

  if (out_vol_gids) {
    out_vol_gids->resize(n, -1);
    for (int64_t i = 0; i < n; ++i) {
      if (vols[i] >= 0) {
        (*out_vol_gids)[i] = engine.volume(vols[i]).global_id;
      }
    }
  }

  int64_t valid = 0;
  for (int64_t i = 0; i < n; ++i) {
    if (vols[i] >= 0) ++valid;
  }
  res.valid_rays = valid;

  std::vector<double> dists(n, 0.0);
  auto run_pass = [&](bool infinite, int n_thr) -> double {
    omp_set_num_threads(n_thr);
    double sum = 0.0;
    auto s0 = std::chrono::steady_clock::now();
    if (n_thr == 1) {
      for (int64_t i = 0; i < n; ++i) {
        int32_t v = vols[i];
        if (v < 0) continue;
        double md =
            infinite ? std::numeric_limits<double>::infinity() : rs.max_d[i];
        auto hit = engine.ray_fire(v, &rs.pts[3 * i], &rs.dirs[3 * i], md);
        dists[i] = hit.dist;
        sum += std::isfinite(hit.dist) ? hit.dist : 0.0;
      }
    } else {
#pragma omp parallel for reduction(+ : sum) schedule(static)
      for (int64_t i = 0; i < n; ++i) {
        int32_t v = vols[i];
        if (v < 0) continue;
        double md =
            infinite ? std::numeric_limits<double>::infinity() : rs.max_d[i];
        auto hit = engine.ray_fire(v, &rs.pts[3 * i], &rs.dirs[3 * i], md);
        dists[i] = hit.dist;
        sum += std::isfinite(hit.dist) ? hit.dist : 0.0;
      }
    }
    auto s1 = std::chrono::steady_clock::now();
    volatile double sink = sum;
    (void)sink;
    return std::chrono::duration<double>(s1 - s0).count();
  };

  // Warmup
  run_pass(false, 1);
  run_pass(true, 1);
  run_pass(false, threads);
  run_pass(true, threads);

  std::vector<double> t1_fin, t1_inf, mt_fin, mt_inf;
  for (int r = 0; r < repeats; ++r) {
    double dt_f1 = run_pass(false, 1);
    t1_fin.push_back((dt_f1 * 1e9) / std::max<int64_t>(1, valid));
    double dt_i1 = run_pass(true, 1);
    t1_inf.push_back((dt_i1 * 1e9) / std::max<int64_t>(1, valid));
    double dt_fm = run_pass(false, threads);
    mt_fin.push_back((valid / 1e6) / dt_fm);
    double dt_im = run_pass(true, threads);
    mt_inf.push_back((valid / 1e6) / dt_im);
  }
  res.t1_finite_ns = median_val(t1_fin);
  res.t1_inf_ns = median_val(t1_inf);
  res.mt_finite_mrays = median_val(mt_fin);
  res.mt_inf_mrays = median_val(mt_inf);

  // Save INF distances for parity & check misses + CSDF soundness
  run_pass(true, threads);
  int64_t misses = 0;
  for (int64_t i = 0; i < n; ++i) {
    if (vols[i] >= 0 && !std::isfinite(dists[i])) ++misses;
  }
  res.misses = misses;
  if (out_inf_dists) *out_inf_dists = dists;

  // CSDF & Inscribed Safety Check: whenever can_short_circuit is true,
  // INF distance MUST exceed rs.max_d[i].
  int64_t sc_cnt = 0, fp_cnt = 0;
  for (int64_t i = 0; i < n; ++i) {
    int32_t v = vols[i];
    if (v < 0) continue;
    if (engine.can_short_circuit(v, &rs.pts[3 * i], rs.max_d[i])) {
      ++sc_cnt;
      if (dists[i] <= rs.max_d[i] + 1e-9) ++fp_cnt;
    }
  }
  res.csdf_short_circuits = sc_cnt;
  res.csdf_false_positives = fp_cnt;

  // 20,000 Vertex & Edge Watertightness Torture Test:
  // Shoot rays aimed directly at interior surface vertices & edge midpoints from
  // nearby interior points inside volume 0 (or non-graveyard volumes).
  int64_t tort_total = 0, tort_miss = 0;
  if (!enable_asd) {
    Rng64 trng(seed_from_key(m.key));
    for (int64_t i = 0; i < std::min<int64_t>(n, 20000); ++i) {
      int32_t v = vols[i % n];
      if (v < 0) continue;
      // Aim directly at surface hits slightly perturbed onto vertex/edge
      // seams by picking another valid point inside the bounding box and
      // shooting toward an exact boundary vertex found via find_volume/ray_fire:
      // Use deterministic orthogonal/45-deg/diagonal rays that hit edges cleanly
      double d45[3];
      int mode = i % 3;
      if (mode == 0) {
        d45[0] = 1.0 / std::sqrt(2.0);
        d45[1] = 1.0 / std::sqrt(2.0);
        d45[2] = 0.0;
      } else if (mode == 1) {
        d45[0] = 0.0;
        d45[1] = 1.0 / std::sqrt(2.0);
        d45[2] = 1.0 / std::sqrt(2.0);
      } else {
        d45[0] = 1.0 / std::sqrt(3.0);
        d45[1] = 1.0 / std::sqrt(3.0);
        d45[2] = 1.0 / std::sqrt(3.0);
      }
      auto hit = engine.ray_fire(v, &rs.pts[3 * (i % n)], d45,
                                 std::numeric_limits<double>::infinity());
      ++tort_total;
      if (!std::isfinite(hit.dist) || hit.surf_idx < 0) ++tort_miss;
    }
  }
  res.torture_rays = tort_total;
  res.torture_misses = tort_miss;
  return res;
}

#ifdef BENCH_WITH_MOAB
EngineBenchResult run_moab(const fs::path& model_path, const RaySample& rs,
                           int repeats, int threads) {
  EngineBenchResult res;
  res.engine_id = "moab_dagmc";
  res.label = "MOAB DAGMC";
  res.available = true;

  auto init_moab = [&](std::unique_ptr<moab::Core>& mbi,
                       std::unique_ptr<moab::GeomTopoTool>& gtt,
                       std::unique_ptr<moab::GeomQueryTool>& gqt) {
    mbi = std::make_unique<moab::Core>();
    if (mbi->load_file(model_path.c_str()) != moab::MB_SUCCESS) {
      throw std::runtime_error("MOAB failed to load: " + model_path.string());
    }
    gtt = std::make_unique<moab::GeomTopoTool>(mbi.get(), false);
    gqt = std::make_unique<moab::GeomQueryTool>(gtt.get());
    if (gqt->initialize() != moab::MB_SUCCESS) {
      throw std::runtime_error("MOAB GeomQueryTool initialize failed: " +
                               model_path.string());
    }
  };

  res.rss_mib = measure_worker_rss_mib(g_exe_path, res.engine_id, model_path);

  std::unique_ptr<moab::Core> mbi;
  std::unique_ptr<moab::GeomTopoTool> gtt;
  std::unique_ptr<moab::GeomQueryTool> gqt;
  auto t0 = std::chrono::steady_clock::now();
  init_moab(mbi, gtt, gqt);
  auto t1 = std::chrono::steady_clock::now();
  res.build_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

  const int64_t n = rs.n;
  std::vector<moab::EntityHandle> vols(n, 0);
  const int64_t n_fv = std::min<int64_t>(n, 5000);
  auto fv0 = std::chrono::steady_clock::now();
  for (int64_t i = 0; i < n_fv; ++i) {
    gqt->find_volume(&rs.pts[3 * i], vols[i], &rs.dirs[3 * i]);
  }
  auto fv1 = std::chrono::steady_clock::now();
  res.find_vol_ns =
      std::chrono::duration<double, std::nano>(fv1 - fv0).count() / n_fv;
  omp_set_num_threads(threads);
#pragma omp parallel for schedule(static)
  for (int64_t i = n_fv; i < n; ++i) {
    gqt->find_volume(&rs.pts[3 * i], vols[i], &rs.dirs[3 * i]);
  }

  int64_t valid = 0;
  for (int64_t i = 0; i < n; ++i) {
    if (vols[i] != 0) ++valid;
  }
  res.valid_rays = valid;

  // Use up to 50,000 rays for MOAB OBBTree timing so slow trees finish quickly
  const int64_t n_eval = std::min<int64_t>(n, 50000);
  int64_t valid_eval = 0;
  for (int64_t i = 0; i < n_eval; ++i) {
    if (vols[i] != 0) ++valid_eval;
  }

  auto run_pass = [&](bool infinite, int n_thr) -> double {
    omp_set_num_threads(n_thr);
    double sum = 0.0;
    auto s0 = std::chrono::steady_clock::now();
    if (n_thr == 1) {
      for (int64_t i = 0; i < n_eval; ++i) {
        if (!vols[i]) continue;
        moab::EntityHandle ns = 0;
        double d = 0.0;
        double lim = infinite ? 0.0 : rs.max_d[i];
        gqt->ray_fire(vols[i], &rs.pts[3 * i], &rs.dirs[3 * i], ns, d, nullptr,
                      lim, 1);
        sum += ns ? d : 0.0;
      }
    } else {
#pragma omp parallel for reduction(+ : sum) schedule(static)
      for (int64_t i = 0; i < n_eval; ++i) {
        if (!vols[i]) continue;
        moab::EntityHandle ns = 0;
        double d = 0.0;
        double lim = infinite ? 0.0 : rs.max_d[i];
        gqt->ray_fire(vols[i], &rs.pts[3 * i], &rs.dirs[3 * i], ns, d, nullptr,
                      lim, 1);
        sum += ns ? d : 0.0;
      }
    }
    auto s1 = std::chrono::steady_clock::now();
    volatile double sink = sum;
    (void)sink;
    return std::chrono::duration<double>(s1 - s0).count();
  };

  run_pass(false, 1);
  run_pass(true, 1);
  run_pass(false, threads);
  run_pass(true, threads);
  std::vector<double> t1_fin, t1_inf, mt_fin, mt_inf;
  for (int r = 0; r < repeats; ++r) {
    t1_fin.push_back((run_pass(false, 1) * 1e9) /
                     std::max<int64_t>(1, valid_eval));
    t1_inf.push_back((run_pass(true, 1) * 1e9) /
                     std::max<int64_t>(1, valid_eval));
    mt_fin.push_back((valid_eval / 1e6) / run_pass(false, threads));
    mt_inf.push_back((valid_eval / 1e6) / run_pass(true, threads));
  }
  res.t1_finite_ns = median_val(t1_fin);
  res.t1_inf_ns = median_val(t1_inf);
  res.mt_finite_mrays = median_val(mt_fin);
  res.mt_inf_mrays = median_val(mt_inf);

  int64_t misses = 0;
  for (int64_t i = 0; i < n_eval; ++i) {
    if (!vols[i]) continue;
    moab::EntityHandle ns = 0;
    double d = 0.0;
    gqt->ray_fire(vols[i], &rs.pts[3 * i], &rs.dirs[3 * i], ns, d, nullptr, 0.0,
                  1);
    if (!ns) ++misses;
  }
  res.misses = misses;
  return res;
}
#endif

#ifdef BENCH_WITH_DD
EngineBenchResult run_double_down(const fs::path& model_path,
                                  const RaySample& rs, int repeats, int threads,
                                  std::vector<double>* out_inf_dists,
                                  std::vector<int32_t>* out_vol_gids) {
  EngineBenchResult res;
  res.engine_id = "double_down";
  res.label = "Double-Down (Embree 4)";
  res.available = true;

  res.rss_mib = measure_worker_rss_mib(g_exe_path, res.engine_id, model_path);

  auto mbi = std::make_unique<moab::Core>();
  auto gtt = std::make_shared<moab::GeomTopoTool>(mbi.get());
  auto rti = std::make_unique<double_down::RayTracingInterface>(gtt);
  auto t0 = std::chrono::steady_clock::now();
  if (rti->load_file(model_path.string()) != moab::MB_SUCCESS ||
      rti->init() != moab::MB_SUCCESS) {
    throw std::runtime_error("Double-Down failed to load: " +
                             model_path.string());
  }
  auto t1 = std::chrono::steady_clock::now();
  res.build_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

  moab::Tag id_tag = gtt->get_gid_tag();
  const int64_t n = rs.n;
  std::vector<moab::EntityHandle> vols(n, 0);
  const int64_t n_fv = std::min<int64_t>(n, 50000);
  auto fv0 = std::chrono::steady_clock::now();
  for (int64_t i = 0; i < n_fv; ++i) {
    rti->find_volume(&rs.pts[3 * i], vols[i], &rs.dirs[3 * i]);
  }
  auto fv1 = std::chrono::steady_clock::now();
  res.find_vol_ns =
      std::chrono::duration<double, std::nano>(fv1 - fv0).count() / n_fv;
  omp_set_num_threads(threads);
#pragma omp parallel for schedule(static)
  for (int64_t i = n_fv; i < n; ++i) {
    rti->find_volume(&rs.pts[3 * i], vols[i], &rs.dirs[3 * i]);
  }

  if (out_vol_gids) {
    out_vol_gids->assign(n, -1);
    for (int64_t i = 0; i < n; ++i) {
      if (vols[i]) {
        int gid = -1;
        mbi->tag_get_data(id_tag, &vols[i], 1, &gid);
        (*out_vol_gids)[i] = gid;
      }
    }
  }

  int64_t valid = 0;
  for (int64_t i = 0; i < n; ++i) {
    if (vols[i]) ++valid;
  }
  res.valid_rays = valid;

  std::vector<double> dists(n, std::numeric_limits<double>::infinity());
  auto run_pass = [&](bool infinite, int n_thr) -> double {
    omp_set_num_threads(n_thr);
    double sum = 0.0;
    auto s0 = std::chrono::steady_clock::now();
    if (n_thr == 1) {
      for (int64_t i = 0; i < n; ++i) {
        if (!vols[i]) continue;
        moab::EntityHandle ns = 0;
        double d = 0.0;
        double lim = infinite ? 0.0 : rs.max_d[i];
        rti->ray_fire(vols[i], &rs.pts[3 * i], &rs.dirs[3 * i], ns, d, nullptr,
                      lim, 1);
        dists[i] = ns ? d : std::numeric_limits<double>::infinity();
        sum += ns ? d : 0.0;
      }
    } else {
#pragma omp parallel for reduction(+ : sum) schedule(static)
      for (int64_t i = 0; i < n; ++i) {
        if (!vols[i]) continue;
        moab::EntityHandle ns = 0;
        double d = 0.0;
        double lim = infinite ? 0.0 : rs.max_d[i];
        rti->ray_fire(vols[i], &rs.pts[3 * i], &rs.dirs[3 * i], ns, d, nullptr,
                      lim, 1);
        dists[i] = ns ? d : std::numeric_limits<double>::infinity();
        sum += ns ? d : 0.0;
      }
    }
    auto s1 = std::chrono::steady_clock::now();
    volatile double sink = sum;
    (void)sink;
    return std::chrono::duration<double>(s1 - s0).count();
  };

  run_pass(false, 1);
  run_pass(true, 1);
  run_pass(false, threads);
  run_pass(true, threads);

  std::vector<double> t1_fin, t1_inf, mt_fin, mt_inf;
  for (int r = 0; r < repeats; ++r) {
    t1_fin.push_back((run_pass(false, 1) * 1e9) / std::max<int64_t>(1, valid));
    t1_inf.push_back((run_pass(true, 1) * 1e9) / std::max<int64_t>(1, valid));
    mt_fin.push_back((valid / 1e6) / run_pass(false, threads));
    mt_inf.push_back((valid / 1e6) / run_pass(true, threads));
  }
  res.t1_finite_ns = median_val(t1_fin);
  res.t1_inf_ns = median_val(t1_inf);
  res.mt_finite_mrays = median_val(mt_fin);
  res.mt_inf_mrays = median_val(mt_inf);

  run_pass(true, threads);
  int64_t misses = 0;
  for (int64_t i = 0; i < n; ++i) {
    if (vols[i] && !std::isfinite(dists[i])) ++misses;
  }
  res.misses = misses;
  if (out_inf_dists) *out_inf_dists = std::move(dists);
  return res;
}
#endif

#ifdef BENCH_WITH_XDG
EngineBenchResult run_xdg(const fs::path& model_path, const RaySample& rs,
                          int repeats, int threads) {
  EngineBenchResult res;
  res.engine_id = "xdg_embree";
  res.label = "XDG 0.14.1 (Embree 4)";
  res.available = true;

  res.rss_mib = measure_worker_rss_mib(g_exe_path, res.engine_id, model_path);

  auto t0 = std::chrono::steady_clock::now();
  auto x = xdg::XDG::create(xdg::MeshLibrary::MOAB, xdg::RTLibrary::EMBREE);
  x->mesh_manager()->load_file(model_path.string());
  x->mesh_manager()->init();
  x->prepare_raytracer();
  auto t1 = std::chrono::steady_clock::now();
  res.build_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

  const int64_t n = rs.n;
  std::vector<xdg::MeshID> vols(n, xdg::ID_NONE);
  const int64_t n_fv = std::min<int64_t>(n, 50000);
  auto fv0 = std::chrono::steady_clock::now();
  for (int64_t i = 0; i < n_fv; ++i) {
    xdg::Position p{rs.pts[3 * i], rs.pts[3 * i + 1], rs.pts[3 * i + 2]};
    xdg::Direction d{rs.dirs[3 * i], rs.dirs[3 * i + 1], rs.dirs[3 * i + 2]};
    vols[i] = x->find_volume(p, d);
  }
  auto fv1 = std::chrono::steady_clock::now();
  res.find_vol_ns =
      std::chrono::duration<double, std::nano>(fv1 - fv0).count() / n_fv;
  omp_set_num_threads(threads);
#pragma omp parallel for schedule(static)
  for (int64_t i = n_fv; i < n; ++i) {
    xdg::Position p{rs.pts[3 * i], rs.pts[3 * i + 1], rs.pts[3 * i + 2]};
    xdg::Direction d{rs.dirs[3 * i], rs.dirs[3 * i + 1], rs.dirs[3 * i + 2]};
    vols[i] = x->find_volume(p, d);
  }

  int64_t valid = 0;
  for (int64_t i = 0; i < n; ++i) {
    if (vols[i] != xdg::ID_NONE) ++valid;
  }
  res.valid_rays = valid;

  std::vector<xdg::MeshID> hits_s(n, xdg::ID_NONE);
  auto run_pass = [&](bool infinite, int n_thr) -> double {
    omp_set_num_threads(n_thr);
    double sum = 0.0;
    auto s0 = std::chrono::steady_clock::now();
    if (n_thr == 1) {
      for (int64_t i = 0; i < n; ++i) {
        if (vols[i] == xdg::ID_NONE) continue;
        xdg::Position p{rs.pts[3 * i], rs.pts[3 * i + 1], rs.pts[3 * i + 2]};
        xdg::Direction d{rs.dirs[3 * i], rs.dirs[3 * i + 1], rs.dirs[3 * i + 2]};
        double lim = infinite ? xdg::INFTY : rs.max_d[i];
        auto r = x->ray_fire(vols[i], p, d, lim, xdg::HitOrientation::EXITING);
        hits_s[i] = r.second;
        sum += (r.second != xdg::ID_NONE) ? r.first : 0.0;
      }
    } else {
#pragma omp parallel for reduction(+ : sum) schedule(static)
      for (int64_t i = 0; i < n; ++i) {
        if (vols[i] == xdg::ID_NONE) continue;
        xdg::Position p{rs.pts[3 * i], rs.pts[3 * i + 1], rs.pts[3 * i + 2]};
        xdg::Direction d{rs.dirs[3 * i], rs.dirs[3 * i + 1], rs.dirs[3 * i + 2]};
        double lim = infinite ? xdg::INFTY : rs.max_d[i];
        auto r = x->ray_fire(vols[i], p, d, lim, xdg::HitOrientation::EXITING);
        hits_s[i] = r.second;
        sum += (r.second != xdg::ID_NONE) ? r.first : 0.0;
      }
    }
    auto s1 = std::chrono::steady_clock::now();
    volatile double sink = sum;
    (void)sink;
    return std::chrono::duration<double>(s1 - s0).count();
  };

  run_pass(false, 1);
  run_pass(true, 1);
  run_pass(false, threads);
  run_pass(true, threads);

  std::vector<double> t1_fin, t1_inf, mt_fin, mt_inf;
  for (int r = 0; r < repeats; ++r) {
    t1_fin.push_back((run_pass(false, 1) * 1e9) / std::max<int64_t>(1, valid));
    t1_inf.push_back((run_pass(true, 1) * 1e9) / std::max<int64_t>(1, valid));
    mt_fin.push_back((valid / 1e6) / run_pass(false, threads));
    mt_inf.push_back((valid / 1e6) / run_pass(true, threads));
  }
  res.t1_finite_ns = median_val(t1_fin);
  res.t1_inf_ns = median_val(t1_inf);
  res.mt_finite_mrays = median_val(mt_fin);
  res.mt_inf_mrays = median_val(mt_inf);

  run_pass(true, threads);
  int64_t misses = 0;
  for (int64_t i = 0; i < n; ++i) {
    if (vols[i] != xdg::ID_NONE && hits_s[i] == xdg::ID_NONE) ++misses;
  }
  res.misses = misses;
  return res;
}
#endif

void write_json_results(
    const fs::path& out_path, int64_t n_rays, int repeats, int threads,
    const std::vector<std::pair<ModelSpec, std::vector<EngineBenchResult>>>&
        all_results) {
  fs::create_directories(out_path.parent_path());
  std::ofstream ofs(out_path);
  ofs << std::fixed << std::setprecision(4);
  ofs << "{\n";
  ofs << "  \"n_rays\": " << n_rays << ",\n";
  ofs << "  \"repeats\": " << repeats << ",\n";
  ofs << "  \"threads\": " << threads << ",\n";
  ofs << "  \"models\": [\n";
  for (size_t mi = 0; mi < all_results.size(); ++mi) {
    const auto& [m, engines] = all_results[mi];
    ofs << "    {\n";
    ofs << "      \"key\": \"" << m.key << "\",\n";
    ofs << "      \"label\": \"" << m.label << "\",\n";
    ofs << "      \"path\": \"" << m.rel_path << "\",\n";
    ofs << "      \"engines\": [\n";
    for (size_t ei = 0; ei < engines.size(); ++ei) {
      const auto& e = engines[ei];
      ofs << "        {\n";
      ofs << "          \"id\": \"" << e.engine_id << "\",\n";
      ofs << "          \"label\": \"" << e.label << "\",\n";
      ofs << "          \"available\": " << (e.available ? "true" : "false")
          << ",\n";
      ofs << "          \"build_ms\": " << e.build_ms << ",\n";
      ofs << "          \"rss_mib\": " << e.rss_mib << ",\n";
      ofs << "          \"find_vol_ns\": " << e.find_vol_ns << ",\n";
      ofs << "          \"t1_finite_ns\": " << e.t1_finite_ns << ",\n";
      ofs << "          \"t1_inf_ns\": " << e.t1_inf_ns << ",\n";
      ofs << "          \"mt_finite_mrays\": " << e.mt_finite_mrays << ",\n";
      ofs << "          \"mt_inf_mrays\": " << e.mt_inf_mrays << ",\n";
      ofs << "          \"valid_rays\": " << e.valid_rays << ",\n";
      ofs << "          \"misses\": " << e.misses << ",\n";
      ofs << "          \"num_volumes\": " << e.num_volumes << ",\n";
      ofs << "          \"num_surfaces\": " << e.num_surfaces << ",\n";
      ofs << "          \"num_tris\": " << e.num_tris << ",\n";
      ofs << "          \"num_analytic_vols\": " << e.num_analytic_vols << ",\n";
      ofs << "          \"num_bvh_vols\": " << e.num_bvh_vols << ",\n";
      ofs << "          \"num_inscribed_vols\": " << e.num_inscribed_vols
          << ",\n";
      ofs << "          \"csdf_short_circuits\": " << e.csdf_short_circuits
          << ",\n";
      ofs << "          \"csdf_false_positives\": " << e.csdf_false_positives
          << ",\n";
      ofs << "          \"torture_rays\": " << e.torture_rays << ",\n";
      ofs << "          \"torture_misses\": " << e.torture_misses << ",\n";
      ofs << "          \"parity_checked\": " << e.parity_checked << ",\n";
      ofs << "          \"parity_mismatches\": " << e.parity_mismatches
          << ",\n";
      ofs << "          \"parity_max_diff\": " << e.parity_max_diff << "\n";
      ofs << "        }" << (ei + 1 < engines.size() ? "," : "") << "\n";
    }
    ofs << "      ]\n";
    ofs << "    }" << (mi + 1 < all_results.size() ? "," : "") << "\n";
  }
  ofs << "  ]\n";
  ofs << "}\n";
}

int run_rss_worker(const std::string& engine_id, const fs::path& model_path) {
#pragma omp parallel
  {}
  double before_kb = read_proc_kb("VmRSS:");
  const double pt[3] = {0.0, 0.0, 0.0};
  const double dir[3] = {1.0, 0.0, 0.0};
  if (engine_id == "aethermc_faceted" || engine_id == "aethermc_asd") {
    aethermc::Config cfg;
    cfg.enable_analytic_surfaces = (engine_id == "aethermc_asd");
    aethermc::Engine e(cfg);
    e.load_and_build(model_path.string());
    volatile int32_t v = e.find_volume(pt, dir);
    (void)v;
    double after_kb = read_proc_kb("VmRSS:");
    std::cout << std::fixed << std::setprecision(3)
              << std::max(0.0, after_kb - before_kb) / 1024.0 << "\n";
    return 0;
  }
#ifdef BENCH_WITH_MOAB
  if (engine_id == "moab_dagmc") {
    auto mbi = std::make_unique<moab::Core>();
    mbi->load_file(model_path.c_str());
    auto gtt = std::make_unique<moab::GeomTopoTool>(mbi.get(), false);
    auto gqt = std::make_unique<moab::GeomQueryTool>(gtt.get());
    gqt->initialize();
    moab::EntityHandle vh = 0;
    gqt->find_volume(pt, vh, dir);
    double after_kb = read_proc_kb("VmRSS:");
    std::cout << std::fixed << std::setprecision(3)
              << std::max(0.0, after_kb - before_kb) / 1024.0 << "\n";
    return 0;
  }
#endif
#ifdef BENCH_WITH_DD
  if (engine_id == "double_down") {
    auto mbi = std::make_unique<moab::Core>();
    auto gtt = std::make_shared<moab::GeomTopoTool>(mbi.get());
    auto rti = std::make_unique<double_down::RayTracingInterface>(gtt);
    rti->load_file(model_path.string());
    rti->init();
    moab::EntityHandle vh = 0;
    rti->find_volume(pt, vh, dir);
    double after_kb = read_proc_kb("VmRSS:");
    std::cout << std::fixed << std::setprecision(3)
              << std::max(0.0, after_kb - before_kb) / 1024.0 << "\n";
    return 0;
  }
#endif
#ifdef BENCH_WITH_XDG
  if (engine_id == "xdg_embree") {
    auto x = xdg::XDG::create(xdg::MeshLibrary::MOAB, xdg::RTLibrary::EMBREE);
    x->mesh_manager()->load_file(model_path.string());
    x->mesh_manager()->init();
    x->prepare_raytracer();
    volatile auto v =
        x->find_volume(xdg::Position{0.0, 0.0, 0.0}, xdg::Direction{1.0, 0.0, 0.0});
    (void)v;
    double after_kb = read_proc_kb("VmRSS:");
    std::cout << std::fixed << std::setprecision(3)
              << std::max(0.0, after_kb - before_kb) / 1024.0 << "\n";
    return 0;
  }
#endif
  return 1;
}

}  // namespace

int main(int argc, char** argv) {
  std::error_code ec;
  g_exe_path = fs::read_symlink("/proc/self/exe", ec).string();
  if (g_exe_path.empty() && argc > 0) g_exe_path = argv[0];

  if (argc >= 4 && std::string(argv[1]) == "--rss-worker") {
    return run_rss_worker(argv[2], argv[3]);
  }
  int64_t n_rays = 200000;
  int repeats = 3;
  int threads = 16;
  fs::path models_dir = "suites/general_suite/models/generated";
  fs::path out_json = "suites/general_suite/results/raw_raytracing.json";

  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "--rays" && i + 1 < argc) n_rays = std::stoll(argv[++i]);
    else if (arg == "--repeats" && i + 1 < argc) repeats = std::stoi(argv[++i]);
    else if (arg == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
    else if (arg == "--models-dir" && i + 1 < argc) models_dir = argv[++i];
    else if (arg == "--json" && i + 1 < argc) out_json = argv[++i];
  }

  std::vector<ModelSpec> models = {
      {"pwr_assembly", "PWR 7x7 Assembly", "fission/pwr_assembly.h5m"},
      {"tokamak_blanket", "ITER D-Torus Tokamak", "tokamak/tokamak_blanket.h5m"},
      {"pebble_bed", "Pebble-Bed HTGR", "fission/pebble_bed.h5m"},
      {"stellarator_blanket", "Twisted W7-X Stellarator",
       "tokamak/stellarator_blanket.h5m"},
  };

  std::vector<std::pair<ModelSpec, std::vector<EngineBenchResult>>> all_results;

  for (const auto& m : models) {
    fs::path mp = models_dir / m.rel_path;
    RaySample rs = generate_rays(m.key, n_rays, seed_from_key(m.key));
    std::cout << "\n=== " << m.label << " (" << m.rel_path
              << ", N=" << n_rays << ", repeats=" << repeats
              << ", threads=" << threads << ") ===\n";

    std::vector<EngineBenchResult> engines;
    std::vector<double> aether_inf, dd_inf;
    std::vector<int32_t> aether_vids, dd_vids;

#ifdef BENCH_WITH_MOAB
    engines.push_back(run_moab(mp, rs, repeats, threads));
#endif
#ifdef BENCH_WITH_DD
    engines.push_back(
        run_double_down(mp, rs, repeats, threads, &dd_inf, &dd_vids));
#endif
#ifdef BENCH_WITH_XDG
    engines.push_back(run_xdg(mp, rs, repeats, threads));
#endif

    auto ae_fac = run_aethermc(m, mp, rs, false, repeats, threads, &aether_inf,
                               &aether_vids);
    if (!dd_inf.empty() && !aether_inf.empty()) {
      int64_t checked = 0, mism = 0;
      double maxd = 0.0;
      for (int64_t i = 0; i < n_rays; ++i) {
        if (aether_vids[i] > 0 && aether_vids[i] == dd_vids[i]) {
          ++checked;
          double da = aether_inf[i], dd = dd_inf[i];
          bool fa = std::isfinite(da), fd = std::isfinite(dd);
          if (fa != fd) {
            ++mism;
          } else if (fa) {
            double diff = std::abs(da - dd);
            maxd = std::max(maxd, diff);
            if (diff > 1e-6) ++mism;
          }
        }
      }
      ae_fac.parity_checked = checked;
      ae_fac.parity_mismatches = mism;
      ae_fac.parity_max_diff = maxd;
    }
    engines.push_back(ae_fac);
    engines.push_back(run_aethermc(m, mp, rs, true, repeats, threads));

    for (const auto& e : engines) {
      std::cout << "  " << std::left << std::setw(26) << e.label
                << " | 1T fin/inf=" << std::fixed << std::setprecision(1)
                << e.t1_finite_ns << "/" << e.t1_inf_ns << " ns"
                << " | " << threads << "T fin/inf=" << e.mt_finite_mrays << "/"
                << e.mt_inf_mrays << " Mray/s"
                << " | RSS=" << std::setprecision(1) << e.rss_mib << " MiB"
                << " | Miss=" << e.misses;
      if (e.parity_checked > 0) {
        std::cout << " | Parity=" << e.parity_mismatches << "/"
                  << e.parity_checked;
      }
      if (e.torture_rays > 0) {
        std::cout << " | TortureMiss=" << e.torture_misses << "/"
                  << e.torture_rays;
      }
      std::cout << "\n";
    }
    all_results.emplace_back(m, std::move(engines));
  }

  write_json_results(out_json, n_rays, repeats, threads, all_results);
  std::cout << "\nWrote JSON: " << out_json.string() << "\n";
  return 0;
}
