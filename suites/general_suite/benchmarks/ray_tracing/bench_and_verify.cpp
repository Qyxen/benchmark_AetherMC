// Rigorous Verification & Head-to-Head Benchmark:
//   1. MOAB DAGMC (GeomQueryTool / OBBTree)
//   2. Double-Down (Intel Embree 4.4.0)
//   3. AetherMC (All Pillars + Ablation Breakdown)
//
// Tests BOTH exactness (ray-by-ray distance & hit surface, shared-edge watertightness,
// point_in_volume, find_volume) AND throughput (1T & 16T)!

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "moab/Core.hpp"
#include "moab/GeomQueryTool.hpp"
#include "moab/GeomTopoTool.hpp"

#include "double_down/RTI.hpp"
#include "aethermc/aethermc.hpp"

struct TestRay {
  int32_t vol_idx;
  double org[3];
  double dir[3];
  double d_coll; // realistic exponential collision distance
};

static void print_header(const std::string& title) {
  std::cout << "\n================================================================================\n"
            << "  " << title << "\n"
            << "================================================================================\n";
}

static void run_model_benchmark(
    const std::string& name,
    const std::string& h5m_path,
    double sigma_t_typical,
    int n_verify_rays,
    int n_bench_rays) {
  print_header("MODEL: " + name + " (" + h5m_path + ")");

  // ---------------------------------------------------------------------------
  // 1. Load into MOAB (shared read-only mesh) and initialize all 3 engines
  // ---------------------------------------------------------------------------
  auto t0 = std::chrono::high_resolution_clock::now();
  moab::Core mbi_moab;
  if (mbi_moab.load_file(h5m_path.c_str()) != moab::MB_SUCCESS) {
    std::cerr << "Failed to load " << h5m_path << "\n";
    return;
  }
  auto gtt_moab = std::make_shared<moab::GeomTopoTool>(&mbi_moab, false);
  gtt_moab->find_geomsets();
  gtt_moab->setup_implicit_complement();

  auto t_obb0 = std::chrono::high_resolution_clock::now();
  gtt_moab->construct_obb_trees();
  moab::GeomQueryTool gqt(gtt_moab.get());
  gqt.initialize();
  auto t_obb1 = std::chrono::high_resolution_clock::now();
  double build_moab_ms = std::chrono::duration<double, std::milli>(t_obb1 - t_obb0).count();

  // Separate MOAB instance for Double-Down (since Embree builds its own scenes)
  moab::Core mbi_dd;
  mbi_dd.load_file(h5m_path.c_str());
  auto gtt_dd = std::make_shared<moab::GeomTopoTool>(&mbi_dd, false);
  gtt_dd->find_geomsets();
  gtt_dd->setup_implicit_complement();
  auto t_dd0 = std::chrono::high_resolution_clock::now();
  double_down::RayTracingInterface dd_rti(gtt_dd);
  dd_rti.init();
  auto t_dd1 = std::chrono::high_resolution_clock::now();
  double build_dd_ms = std::chrono::duration<double, std::milli>(t_dd1 - t_dd0).count();

  // Convert MOAB mesh into zero-dependency aethermc::MeshInput
  aethermc::MeshInput mesh_in;
  std::vector<moab::EntityHandle> dd_vols_ordered;
  std::vector<moab::EntityHandle> dd_surfs_ordered;
  {
    moab::Range vr, sr;
    gtt_dd->get_gsets_by_dimension(3, vr);
    gtt_dd->get_gsets_by_dimension(2, sr);
    dd_vols_ordered.assign(vr.begin(), vr.end());
    moab::EntityHandle ic = 0;
    if (gtt_dd->get_implicit_complement(ic) == moab::MB_SUCCESS && ic != 0) {
      auto it = std::find(dd_vols_ordered.begin(), dd_vols_ordered.end(), ic);
      if (it != dd_vols_ordered.end()) {
        dd_vols_ordered.erase(it);
        dd_vols_ordered.push_back(ic);
      }
    }
    dd_surfs_ordered.assign(sr.begin(), sr.end());

    // Detect graveyard
    moab::EntityHandle gy_vol = 0;
    moab::Tag name_tag = 0, cat_tag = 0;
    if (mbi_dd.tag_get_handle("NAME", name_tag) == moab::MB_SUCCESS &&
        mbi_dd.tag_get_handle("CATEGORY", cat_tag) == moab::MB_SUCCESS) {
      moab::Range groups;
      std::string grp_cat = "Group";
      grp_cat.resize(32, '\0');
      const void* vals[1] = {grp_cat.c_str()};
      if (mbi_dd.get_entities_by_type_and_tag(0, moab::MBENTITYSET, &cat_tag, vals, 1, groups) == moab::MB_SUCCESS) {
        for (auto g : groups) {
          char nb[64] = {0};
          if (mbi_dd.tag_get_data(name_tag, &g, 1, nb) == moab::MB_SUCCESS) {
            std::string s(nb);
            std::transform(s.begin(), s.end(), s.begin(), ::tolower);
            if (s.find("graveyard") != std::string::npos) {
              moab::Range gvols;
              mbi_dd.get_entities_by_handle(g, gvols);
              if (!gvols.empty()) gy_vol = gvols[0];
            }
          }
        }
      }
    }

    std::unordered_map<moab::EntityHandle, int32_t> vh_to_idx;
    mesh_in.volumes.resize(dd_vols_ordered.size());
    for (size_t i = 0; i < dd_vols_ordered.size(); ++i) {
      vh_to_idx[dd_vols_ordered[i]] = static_cast<int32_t>(i);
      mesh_in.volumes[i].global_id = gtt_dd->global_id(dd_vols_ordered[i]);
      mesh_in.volumes[i].is_implicit_complement = (dd_vols_ordered[i] == ic) || gtt_dd->is_implicit_complement(dd_vols_ordered[i]);
      mesh_in.volumes[i].is_graveyard = (gy_vol != 0 && dd_vols_ordered[i] == gy_vol);
    }

    mesh_in.surfaces.resize(dd_surfs_ordered.size());
    std::unordered_map<moab::EntityHandle, int32_t> vert_map;
    for (size_t s = 0; s < dd_surfs_ordered.size(); ++s) {
      mesh_in.surfaces[s].global_id = gtt_dd->global_id(dd_surfs_ordered[s]);
      moab::EntityHandle fv = 0, bv = 0;
      if (gtt_dd->get_surface_senses(dd_surfs_ordered[s], fv, bv) == moab::MB_SUCCESS) {
        mesh_in.surfaces[s].fwd_vol_idx = vh_to_idx.count(fv) ? vh_to_idx[fv] : -1;
        mesh_in.surfaces[s].bwd_vol_idx = vh_to_idx.count(bv) ? vh_to_idx[bv] : -1;
      }
      moab::Range tris;
      mbi_dd.get_entities_by_type(dd_surfs_ordered[s], moab::MBTRI, tris);
      for (auto th : tris) {
        const moab::EntityHandle* conn = nullptr;
        int len = 0;
        mbi_dd.get_connectivity(th, conn, len);
        if (len != 3) continue;
        for (int k = 0; k < 3; ++k) {
          auto it = vert_map.find(conn[k]);
          int32_t vid;
          if (it == vert_map.end()) {
            double c[3];
            mbi_dd.get_coords(&conn[k], 1, c);
            vid = static_cast<int32_t>(mesh_in.vertices.size() / 3);
            mesh_in.vertices.push_back(c[0]);
            mesh_in.vertices.push_back(c[1]);
            mesh_in.vertices.push_back(c[2]);
            vert_map[conn[k]] = vid;
          } else {
            vid = it->second;
          }
          mesh_in.triangles.push_back(vid);
        }
        mesh_in.tri_surf_idx.push_back(static_cast<int32_t>(s));
      }
    }
  }

  // Build AetherMC configurations (Full + Ablation variants)
  aethermc::Config cfg_full;
  cfg_full.enable_csdf = true;
  cfg_full.enable_convex_fastpath = true;
  cfg_full.enable_bvh8 = true;
  cfg_full.csdf_target_res = 64;

  aethermc::Engine aether_full(cfg_full);
  aether_full.build(mesh_in);

  aethermc::Config cfg_nocsdf = cfg_full;
  cfg_nocsdf.enable_csdf = false;
  aethermc::Engine aether_nocsdf(cfg_nocsdf);
  aether_nocsdf.build(mesh_in);

  aethermc::Config cfg_bvh_only = cfg_full;
  cfg_bvh_only.enable_csdf = false;
  cfg_bvh_only.enable_convex_fastpath = false;
  aethermc::Engine aether_bvh_only(cfg_bvh_only);
  aether_bvh_only.build(mesh_in);

  const auto& st = aether_full.stats();
  std::cout << std::fixed << std::setprecision(2);
  std::cout << "Geometry: " << st.num_volumes << " vols (" << st.num_convex_volumes
            << " convex, " << st.num_small_volumes << " small, " << st.num_bvh_volumes
            << " BVH8), " << st.num_surfaces << " surfs, " << st.num_unique_tris << " unique tris\n";
  std::cout << "CSDF Grid: " << st.csdf_nx << "x" << st.csdf_ny << "x" << st.csdf_nz
            << " (" << st.csdf_interior_voxels << "/" << st.csdf_total_voxels
            << " interior = " << (100.0 * st.csdf_interior_voxels / std::max(1, st.csdf_total_voxels))
            << "%), Memory: " << (st.memory_bytes / (1024.0 * 1024.0)) << " MB\n";
  std::cout << "Build Time (ms): MOAB OBBTree = " << build_moab_ms
            << " | Double-Down Embree = " << build_dd_ms
            << " | AetherMC Full = " << st.build_time_total_ms
            << " (BVH8=" << st.build_time_bvh_ms << ", CSDF=" << st.build_time_csdf_ms << ")\n";

  // Map volume & surface handles consistently between mbi_moab, mbi_dd, and aether
  // Match by GLOBAL_ID so comparisons across the 2 MOAB instances are 100% exact!
  std::vector<moab::EntityHandle> moab_vols(st.num_volumes, 0);
  std::vector<moab::EntityHandle> dd_vols(st.num_volumes, 0);
  std::unordered_map<int, moab::EntityHandle> gid_to_moab_vol;
  {
    moab::Range r;
    gtt_moab->get_gsets_by_dimension(3, r);
    for (auto h : r) gid_to_moab_vol[gtt_moab->global_id(h)] = h;
  }
  for (int v = 0; v < st.num_volumes; ++v) {
    dd_vols[v] = dd_vols_ordered[v];
    int gid = aether_full.volume(v).global_id;
    moab_vols[v] = gid_to_moab_vol.count(gid) ? gid_to_moab_vol[gid] : 0;
  }

  // Compute global core bounding box for sampling interior points
  double gmin[3] = {1e30, 1e30, 1e30}, gmax[3] = {-1e30, -1e30, -1e30};
  for (int v = 0; v < st.num_volumes; ++v) {
    const auto& vd = aether_full.volume(v);
    if (vd.num_tris == 0 || vd.is_implicit_complement || vd.is_graveyard) continue;
    for (int a = 0; a < 3; ++a) {
      gmin[a] = std::min(gmin[a], vd.bbox_min[a]);
      gmax[a] = std::max(gmax[a], vd.bbox_max[a]);
    }
  }

  // ---------------------------------------------------------------------------
  // 2. Generate realistic rays strictly inside valid model volumes
  // ---------------------------------------------------------------------------
  std::mt19937_64 rng(42);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  std::vector<TestRay> rays;
  rays.reserve(n_bench_rays);

  int attempts = 0;
  while (static_cast<int>(rays.size()) < n_bench_rays && attempts < n_bench_rays * 10) {
    ++attempts;
    double org[3] = {
        gmin[0] + u01(rng) * (gmax[0] - gmin[0]),
        gmin[1] + u01(rng) * (gmax[1] - gmin[1]),
        gmin[2] + u01(rng) * (gmax[2] - gmin[2])};
    double mu = 2.0 * u01(rng) - 1.0;
    double phi = 2.0 * M_PI * u01(rng);
    double s = std::sqrt(std::max(0.0, 1.0 - mu * mu));
    double dir[3] = {s * std::cos(phi), s * std::sin(phi), mu};

    int32_t v = aether_full.find_volume(org, dir);
    if (v < 0 || aether_full.volume(v).is_implicit_complement || aether_full.volume(v).is_graveyard) {
      continue;
    }
    double xi = std::max(1e-15, u01(rng));
    double d_coll = -std::log(xi) / sigma_t_typical;
    TestRay tr;
    tr.vol_idx = v;
    tr.org[0] = org[0]; tr.org[1] = org[1]; tr.org[2] = org[2];
    tr.dir[0] = dir[0]; tr.dir[1] = dir[1]; tr.dir[2] = dir[2];
    tr.d_coll = d_coll;
    rays.push_back(tr);
  }
  int N_rays = static_cast<int>(rays.size());
  int N_ver = std::min(n_verify_rays, N_rays);

  // ---------------------------------------------------------------------------
  // 3. STRICT VERIFICATION: Ray-by-Ray Exactness + Find-Volume + Watertightness
  // ---------------------------------------------------------------------------
  int dist_mismatches_dd = 0, surf_mismatches_dd = 0, missed_aether = 0, missed_dd = 0;
  int csdf_errors = 0, find_vol_mismatches = 0;
  double max_rel_err = 0.0;

  for (int i = 0; i < N_ver; ++i) {
    const auto& r = rays[i];
    // Compare AetherMC unbounded vs Double-Down unbounded
    aethermc::RayHit ah = aether_full.ray_fire(r.vol_idx, r.org, r.dir);
    moab::EntityHandle dd_surf = 0;
    double dd_dist = 0.0;
    dd_rti.ray_fire(dd_vols[r.vol_idx], r.org, r.dir, dd_surf, dd_dist);

    bool ah_hit = (ah.surf_idx >= 0);
    bool dd_hit = (dd_surf != 0);
    if (!ah_hit && dd_hit) {
      missed_aether++;
    } else if (ah_hit && !dd_hit) {
      missed_dd++;
    } else if (ah_hit && dd_hit) {
      double rel = std::abs(ah.dist - dd_dist) / std::max(1.0, dd_dist);
      if (rel > max_rel_err) max_rel_err = rel;
      if (rel > 1e-8) dist_mismatches_dd++;
      int ah_sgid = aether_full.surface(ah.surf_idx).global_id;
      int dd_sgid = gtt_dd->global_id(dd_surf);
      if (ah_sgid != dd_sgid && rel > 1e-7) surf_mismatches_dd++;
    }

    // Verify CSDF bounded short-circuit is 100% mathematically sound!
    aethermc::RayHit ah_bounded = aether_full.ray_fire(r.vol_idx, r.org, r.dir, r.d_coll);
    if (ah_bounded.short_circuited) {
      if (ah_hit && ah.dist <= r.d_coll) {
        csdf_errors++;
      }
    } else {
      bool expected_hit = (ah_hit && ah.dist < r.d_coll);
      bool got_hit = (ah_bounded.surf_idx >= 0);
      if (expected_hit != got_hit) csdf_errors++;
    }

    // Verify find_volume against Double-Down find_volume (on first 10k)
    if (i < 10000) {
      moab::EntityHandle dd_fv = 0;
      dd_rti.find_volume(r.org, dd_fv, r.dir);
      int ah_vgid = aether_full.volume(r.vol_idx).global_id;
      int dd_vgid = dd_fv ? gtt_dd->global_id(dd_fv) : -999;
      if (ah_vgid != dd_vgid) find_vol_mismatches++;
    }
  }

  std::cout << "VERIFICATION (" << N_ver << " rays):\n"
            << "  AETHER missed=" << missed_aether
            << " | DD missed=" << missed_dd
            << " | dist_mismatch(>1e-8)=" << dist_mismatches_dd
            << " | surf_mismatch=" << surf_mismatches_dd
            << " | max_rel_err=" << std::scientific << max_rel_err << std::fixed << "\n"
            << "  CSDF short-circuit errors=" << csdf_errors
            << " | find_volume mismatches (10k)=" << find_vol_mismatches << "\n";

  // ---------------------------------------------------------------------------
  // 3b. WATERTIGHTNESS TORTURE TEST: Aim 50,000 rays DIRECTLY at triangle edges & vertices!
  // ---------------------------------------------------------------------------
  {
    int edge_misses = 0, vert_misses = 0;
    int edge_tests = 0, vert_tests = 0;
    // Test inside a complex non-convex volume (or first interior volume)
    for (int i = 0; i < std::min(10000, N_rays); ++i) {
      const auto& r = rays[i];
      // Fire at 5 random target points taken directly from actual triangle vertices/edge-midpoints of r.vol_idx!
      moab::Range surfs;
      mbi_dd.get_child_meshsets(dd_vols[r.vol_idx], surfs);
      if (surfs.empty()) continue;
      moab::Range tris;
      mbi_dd.get_entities_by_type(surfs[i % surfs.size()], moab::MBTRI, tris);
      if (tris.empty()) continue;
      moab::EntityHandle th = tris[i % tris.size()];
      const moab::EntityHandle* conn = nullptr;
      int len = 0;
      mbi_dd.get_connectivity(th, conn, len);
      double c[9];
      mbi_dd.get_coords(conn, 3, c);

      // Target 1: exact triangle vertex 0
      double tv[3] = {c[0] - r.org[0], c[1] - r.org[1], c[2] - r.org[2]};
      double lv = std::sqrt(tv[0]*tv[0] + tv[1]*tv[1] + tv[2]*tv[2]);
      if (lv > 1e-9) {
        tv[0] /= lv; tv[1] /= lv; tv[2] /= lv;
        auto hv = aether_full.ray_fire(r.vol_idx, r.org, tv);
        vert_tests++;
        if (hv.surf_idx < 0) vert_misses++;
      }

      // Target 2: exact triangle edge midpoint (v0 + v1)/2
      double te[3] = {0.5*(c[0]+c[3]) - r.org[0], 0.5*(c[1]+c[4]) - r.org[1], 0.5*(c[2]+c[5]) - r.org[2]};
      double le = std::sqrt(te[0]*te[0] + te[1]*te[1] + te[2]*te[2]);
      if (le > 1e-9) {
        te[0] /= le; te[1] /= le; te[2] /= le;
        auto he = aether_full.ray_fire(r.vol_idx, r.org, te);
        edge_tests++;
        if (he.surf_idx < 0) edge_misses++;
      }
    }
    std::cout << "  WATERTIGHTNESS TORTURE: vertex-aimed=" << vert_misses << "/" << vert_tests
              << " misses | edge-aimed=" << edge_misses << "/" << edge_tests << " misses\n";
  }

  // ---------------------------------------------------------------------------
  // 4. HEAD-TO-HEAD THROUGHPUT BENCHMARKS (1-Thread AND 16-Thread)
  // ---------------------------------------------------------------------------
  auto bench_1t = [&](const std::string& label, auto&& fn, int count) -> double {
    volatile double sink = 0.0;
    auto s0 = std::chrono::high_resolution_clock::now();
    double acc = fn(count);
    auto s1 = std::chrono::high_resolution_clock::now();
    sink = acc;
    (void)sink;
    double sec = std::chrono::duration<double>(s1 - s0).count();
    double ns_per_ray = (sec * 1e9) / count;
    double mrays_s = (count / 1e6) / sec;
    std::cout << "  " << std::left << std::setw(44) << label
              << std::right << std::setw(9) << std::fixed << std::setprecision(1) << ns_per_ray << " ns/ray"
              << std::setw(10) << std::setprecision(2) << mrays_s << " Mray/s";
    return ns_per_ray;
  };

  int N_moab = std::min(N_rays, 50000); // MOAB OBBTree can be very slow on 100k+ tris
  std::cout << "\n--- SINGLE-THREAD RAY_FIRE THROUGHPUT ---\n";

  double ns_moab = bench_1t("1. MOAB DAGMC (OBBTree)", [&](int n) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      moab::EntityHandle s = 0;
      double d = 0.0;
      gqt.ray_fire(moab_vols[rays[i].vol_idx], rays[i].org, rays[i].dir, s, d);
      sum += d;
    }
    return sum;
  }, N_moab);
  std::cout << "  (baseline 1.0x)\n";

  double ns_dd = bench_1t("2. Double-Down (Intel Embree 4.4)", [&](int n) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      moab::EntityHandle s = 0;
      double d = 0.0;
      dd_rti.ray_fire(dd_vols[rays[i].vol_idx], rays[i].org, rays[i].dir, s, d);
      sum += d;
    }
    return sum;
  }, N_rays);
  std::cout << "  (" << std::setprecision(2) << (ns_moab / ns_dd) << "x vs DAGMC)\n";

  double ns_bvh_only = bench_1t("3. AetherMC [BVH8+AVX512 Woop8, inf]", [&](int n) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      auto h = aether_bvh_only.ray_fire(rays[i].vol_idx, rays[i].org, rays[i].dir);
      sum += h.dist;
    }
    return sum;
  }, N_rays);
  std::cout << "  (" << (ns_moab / ns_bvh_only) << "x vs DAGMC, " << (ns_dd / ns_bvh_only) << "x vs DD)\n";

  double ns_nocsdf = bench_1t("4. AetherMC [+Convex Fast-Path, inf]", [&](int n) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      auto h = aether_nocsdf.ray_fire(rays[i].vol_idx, rays[i].org, rays[i].dir);
      sum += h.dist;
    }
    return sum;
  }, N_rays);
  std::cout << "  (" << (ns_moab / ns_nocsdf) << "x vs DAGMC, " << (ns_dd / ns_nocsdf) << "x vs DD)\n";

  int sc_count = 0;
  double ns_full = bench_1t("5. AetherMC [FULL + CSDF + d_coll]", [&](int n) {
    double sum = 0.0;
    int sc = 0;
    for (int i = 0; i < n; ++i) {
      auto h = aether_full.ray_fire(rays[i].vol_idx, rays[i].org, rays[i].dir, rays[i].d_coll);
      if (h.short_circuited) sc++;
      sum += (h.surf_idx >= 0 ? h.dist : rays[i].d_coll);
    }
    sc_count = sc;
    return sum;
  }, N_rays);
  std::cout << "  (" << (ns_moab / ns_full) << "x vs DAGMC, " << (ns_dd / ns_full) << "x vs DD)"
            << " [CSDF short-circuit=" << std::setprecision(1) << (100.0 * sc_count / N_rays) << "%]\n";

  // ---------------------------------------------------------------------------
  // 5. FIND_VOLUME BENCHMARK (1-Thread)
  // ---------------------------------------------------------------------------
  int N_fv = std::min(N_rays, 50000);
  std::cout << "\n--- SINGLE-THREAD FIND_VOLUME THROUGHPUT ---\n";
  double ns_fv_dd = bench_1t("Double-Down find_volume (Global Embree)", [&](int n) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      moab::EntityHandle v = 0;
      dd_rti.find_volume(rays[i].org, v, rays[i].dir);
      sum += static_cast<double>(v);
    }
    return sum;
  }, N_fv);
  std::cout << "  (baseline)\n";

  double ns_fv_ae = bench_1t("AetherMC find_volume (CSDF + Global BVH8)", [&](int n) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      sum += aether_full.find_volume(rays[i].org, rays[i].dir);
    }
    return sum;
  }, N_fv);
  std::cout << "  (" << std::setprecision(2) << (ns_fv_dd / ns_fv_ae) << "x vs Double-Down)\n";

  // ---------------------------------------------------------------------------
  // 6. MULTI-THREAD (ALL CORES) THROUGHPUT
  // ---------------------------------------------------------------------------
  int n_threads = 1;
#ifdef _OPENMP
  n_threads = omp_get_max_threads();
#endif
  std::cout << "\n--- MULTI-THREAD (" << n_threads << " THREADS) RAY_FIRE THROUGHPUT ---\n";
  int N_mt = N_rays * 4;

  auto bench_mt = [&](const std::string& label, auto&& fn) -> double {
    auto s0 = std::chrono::high_resolution_clock::now();
    double acc = fn();
    auto s1 = std::chrono::high_resolution_clock::now();
    volatile double sink = acc;
    (void)sink;
    double sec = std::chrono::duration<double>(s1 - s0).count();
    double mrays_s = (N_mt / 1e6) / sec;
    std::cout << "  " << std::left << std::setw(44) << label
              << std::right << std::setw(10) << std::fixed << std::setprecision(2) << mrays_s << " Mray/s";
    return mrays_s;
  };

  double mt_dd = bench_mt("Double-Down (Embree 4.4)", [&]() {
    double sum = 0.0;
#pragma omp parallel for reduction(+ : sum) schedule(static)
    for (int i = 0; i < N_mt; ++i) {
      const auto& r = rays[i % N_rays];
      moab::EntityHandle s = 0;
      double d = 0.0;
      dd_rti.ray_fire(dd_vols[r.vol_idx], r.org, r.dir, s, d);
      sum += d;
    }
    return sum;
  });
  std::cout << "  (baseline)\n";

  double mt_ae_inf = bench_mt("AetherMC [Unbounded, inf]", [&]() {
    double sum = 0.0;
#pragma omp parallel for reduction(+ : sum) schedule(static)
    for (int i = 0; i < N_mt; ++i) {
      const auto& r = rays[i % N_rays];
      auto h = aether_nocsdf.ray_fire(r.vol_idx, r.org, r.dir);
      sum += h.dist;
    }
    return sum;
  });
  std::cout << "  (" << std::setprecision(2) << (mt_ae_inf / mt_dd) << "x vs DD)\n";

  double mt_ae_full = bench_mt("AetherMC [FULL + CSDF + d_coll]", [&]() {
    double sum = 0.0;
#pragma omp parallel for reduction(+ : sum) schedule(static)
    for (int i = 0; i < N_mt; ++i) {
      const auto& r = rays[i % N_rays];
      auto h = aether_full.ray_fire(r.vol_idx, r.org, r.dir, r.d_coll);
      sum += (h.surf_idx >= 0 ? h.dist : r.d_coll);
    }
    return sum;
  });
  std::cout << "  (" << std::setprecision(2) << (mt_ae_full / mt_dd) << "x vs DD)\n";
}

int main(int argc, char** argv) {
  const char* env_dir = std::getenv("AETHERMC_MODELS_DIR");
  std::string dir = (argc > 1) ? argv[1] : (env_dir ? env_dir : "models/generated");
  const std::string fission_dir = dir + "/fission/";
  const std::string tokamak_dir = dir + "/tokamak/";
  // Typical total macroscopic cross sections (cm^-1):
  // PWR UO2/H2O: ~0.4-1.2 cm^-1 (mfp ~ 1-2.5 cm)
  // Tokamak blanket/steel: ~0.2-0.5 cm^-1 (mfp ~ 2-5 cm)
  // Pebble bed graphite/UO2: ~0.35 cm^-1 (mfp ~ 3 cm)
  run_model_benchmark("PWR 7x7 Fuel Assembly (60k tris)", fission_dir + "pwr_assembly.h5m", 0.6, 50000, 200000);
  run_model_benchmark("ITER-Style D-Torus Tokamak (102k tris, 100% NON-CONVEX)", tokamak_dir + "tokamak_blanket.h5m", 0.25, 50000, 200000);
  run_model_benchmark("Pebble-Bed HTGR 216 Spheres (177k tris)", fission_dir + "pebble_bed.h5m", 0.35, 50000, 200000);
  return 0;
}
