// =============================================================================
// generate_models.cpp
// Watertight Conformal DAGMC (.h5m) Benchmark Model Generator
//
// Generates four strictly nested, 2-manifold conformal CAD geometries:
//   1. fission/pwr_assembly.h5m        (7x7 PWR Fuel Assembly, ~35k tris)
//   2. tokamak/tokamak_blanket.h5m     (ITER-scale D-Torus Tokamak, ~102k tris)
//   3. fission/pebble_bed.h5m          (216-Pebble HTGR Core, ~179k tris)
//   4. tokamak/stellarator_blanket.h5m (5-Period Twisted W7-X Stellarator, ~96k tris)
//
// Every volume is bounded by closed conformal 2-manifold surfaces with explicit
// two-sided GEOM_SENSE_2 topology and explicit mat:<name> groups (including
// mat:void on empty chambers and mat:Graveyard on the outer boundary shell).
// =============================================================================

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "MBTagConventions.hpp"
#include "moab/Core.hpp"
#include "moab/GeomTopoTool.hpp"

namespace fs = std::filesystem;

namespace {

constexpr double PI = 3.14159265358979323846;

class DagBuilder {
 public:
  DagBuilder() : gtt_(&mb_) {
    int zero = 0;
    mb_.tag_get_handle(GEOM_DIMENSION_TAG_NAME, 1, moab::MB_TYPE_INTEGER,
                       geom_tag_, moab::MB_TAG_SPARSE | moab::MB_TAG_CREAT,
                       &zero);
    mb_.tag_get_handle(GLOBAL_ID_TAG_NAME, 1, moab::MB_TYPE_INTEGER, id_tag_,
                       moab::MB_TAG_DENSE | moab::MB_TAG_CREAT, &zero);
    mb_.tag_get_handle(CATEGORY_TAG_NAME, 32, moab::MB_TYPE_OPAQUE, cat_tag_,
                       moab::MB_TAG_SPARSE | moab::MB_TAG_CREAT);
    mb_.tag_get_handle(NAME_TAG_NAME, 32, moab::MB_TYPE_OPAQUE, name_tag_,
                       moab::MB_TAG_SPARSE | moab::MB_TAG_CREAT);
  }

  moab::EntityHandle create_volume(const std::string& mat_name) {
    moab::EntityHandle vol = 0;
    mb_.create_meshset(moab::MESHSET_SET, vol);
    int dim = 3;
    int gid = next_vol_id_++;
    mb_.tag_set_data(geom_tag_, &vol, 1, &dim);
    mb_.tag_set_data(id_tag_, &vol, 1, &gid);
    set_opaque_tag(cat_tag_, vol, "Volume");
    mat_groups_[mat_name].push_back(vol);
    return vol;
  }

  moab::EntityHandle create_surface(moab::EntityHandle fwd_vol,
                                    moab::EntityHandle bwd_vol) {
    moab::EntityHandle surf = 0;
    mb_.create_meshset(moab::MESHSET_SET, surf);
    int dim = 2;
    int gid = next_surf_id_++;
    mb_.tag_set_data(geom_tag_, &surf, 1, &dim);
    mb_.tag_set_data(id_tag_, &surf, 1, &gid);
    set_opaque_tag(cat_tag_, surf, "Surface");

    if (fwd_vol) {
      mb_.add_parent_child(fwd_vol, surf);
      gtt_.set_sense(surf, fwd_vol, moab::SENSE_FORWARD);
    }
    if (bwd_vol) {
      mb_.add_parent_child(bwd_vol, surf);
      gtt_.set_sense(surf, bwd_vol, moab::SENSE_REVERSE);
    }
    return surf;
  }

  moab::EntityHandle add_vertex(double x, double y, double z) {
    double coords[3] = {x, y, z};
    moab::EntityHandle v = 0;
    mb_.create_vertex(coords, v);
    return v;
  }

  void add_tri(moab::EntityHandle surf, moab::EntityHandle v0,
               moab::EntityHandle v1, moab::EntityHandle v2) {
    moab::EntityHandle conn[3] = {v0, v1, v2};
    moab::EntityHandle tri = 0;
    mb_.create_element(moab::MBTRI, conn, 3, tri);
    mb_.add_entities(surf, &tri, 1);
    ++total_tris_;
  }

  // Axis-aligned box whose outward normals point OUT of the enclosed box
  void add_box_surface(moab::EntityHandle fwd_vol, moab::EntityHandle bwd_vol,
                       double x0, double y0, double z0, double x1, double y1,
                       double z1) {
    moab::EntityHandle surf = create_surface(fwd_vol, bwd_vol);
    moab::EntityHandle v[8] = {
        add_vertex(x0, y0, z0), add_vertex(x1, y0, z0),
        add_vertex(x1, y1, z0), add_vertex(x0, y1, z0),
        add_vertex(x0, y0, z1), add_vertex(x1, y0, z1),
        add_vertex(x1, y1, z1), add_vertex(x0, y1, z1),
    };
    // Outward winding per face
    const int faces[12][3] = {
        {0, 2, 1}, {0, 3, 2},  // -Z
        {4, 5, 6}, {4, 6, 7},  // +Z
        {0, 1, 5}, {0, 5, 4},  // -Y
        {3, 7, 6}, {3, 6, 2},  // +Y
        {0, 4, 7}, {0, 7, 3},  // -X
        {1, 2, 6}, {1, 6, 5},  // +X
    };
    for (int f = 0; f < 12; ++f) {
      add_tri(surf, v[faces[f][0]], v[faces[f][1]], v[faces[f][2]]);
    }
  }

  // Closed Z-aligned cylinder centered at (cx, cy) over [z0, z1], radius R
  void add_cylinder_surface(moab::EntityHandle fwd_vol,
                            moab::EntityHandle bwd_vol, double cx, double cy,
                            double z0, double z1, double r, int n_seg) {
    moab::EntityHandle surf = create_surface(fwd_vol, bwd_vol);
    moab::EntityHandle vc_bot = add_vertex(cx, cy, z0);
    moab::EntityHandle vc_top = add_vertex(cx, cy, z1);
    std::vector<moab::EntityHandle> bot(n_seg), top(n_seg);
    for (int i = 0; i < n_seg; ++i) {
      double a = 2.0 * PI * i / n_seg;
      double x = cx + r * std::cos(a);
      double y = cy + r * std::sin(a);
      bot[i] = add_vertex(x, y, z0);
      top[i] = add_vertex(x, y, z1);
    }
    for (int i = 0; i < n_seg; ++i) {
      int j = (i + 1) % n_seg;
      // Side quad split cleanly along diagonal
      add_tri(surf, bot[i], bot[j], top[j]);
      add_tri(surf, bot[i], top[j], top[i]);
      // Bottom cap (-Z outward)
      add_tri(surf, vc_bot, bot[j], bot[i]);
      // Top cap (+Z outward)
      add_tri(surf, vc_top, top[i], top[j]);
    }
  }

  // Closed UV-sphere centered at (cx, cy, cz), radius R
  void add_sphere_surface(moab::EntityHandle fwd_vol,
                          moab::EntityHandle bwd_vol, double cx, double cy,
                          double cz, double r, int n_lat, int n_lon) {
    moab::EntityHandle surf = create_surface(fwd_vol, bwd_vol);
    moab::EntityHandle north = add_vertex(cx, cy, cz + r);
    moab::EntityHandle south = add_vertex(cx, cy, cz - r);

    std::vector<std::vector<moab::EntityHandle>> rings(
        n_lat - 1, std::vector<moab::EntityHandle>(n_lon));
    for (int i = 1; i < n_lat; ++i) {
      double phi = PI * i / n_lat;
      double z = cz + r * std::cos(phi);
      double rp = r * std::sin(phi);
      for (int j = 0; j < n_lon; ++j) {
        double theta = 2.0 * PI * j / n_lon;
        rings[i - 1][j] =
            add_vertex(cx + rp * std::cos(theta), cy + rp * std::sin(theta), z);
      }
    }

    for (int j = 0; j < n_lon; ++j) {
      int jn = (j + 1) % n_lon;
      add_tri(surf, north, rings[0][j], rings[0][jn]);
      add_tri(surf, south, rings[n_lat - 2][jn], rings[n_lat - 2][j]);
    }
    for (int i = 0; i < n_lat - 2; ++i) {
      for (int j = 0; j < n_lon; ++j) {
        int jn = (j + 1) % n_lon;
        add_tri(surf, rings[i][j], rings[i + 1][j], rings[i + 1][jn]);
        add_tri(surf, rings[i][j], rings[i + 1][jn], rings[i][jn]);
      }
    }
  }

  // Parametric closed torus grid: fn(theta, phi) -> (x, y, z)
  // Triangle winding checked so normal points AWAY from the axis curve!
  template <typename PointFn, typename CenterFn>
  void add_toroidal_surface(moab::EntityHandle fwd_vol,
                            moab::EntityHandle bwd_vol, int n_phi, int n_theta,
                            PointFn pt_fn, CenterFn axis_fn) {
    moab::EntityHandle surf = create_surface(fwd_vol, bwd_vol);
    std::vector<std::vector<moab::EntityHandle>> grid(
        n_phi, std::vector<moab::EntityHandle>(n_theta));

    for (int ip = 0; ip < n_phi; ++ip) {
      double phi = 2.0 * PI * ip / n_phi;
      for (int it = 0; it < n_theta; ++it) {
        double theta = 2.0 * PI * it / n_theta;
        auto p = pt_fn(theta, phi);
        grid[ip][it] = add_vertex(p[0], p[1], p[2]);
      }
    }

    // Verify outward orientation once at (ip=0, it=0) relative to magnetic axis
    auto p00 = pt_fn(0.0, 0.0);
    auto p10 = pt_fn(0.0, 2.0 * PI / n_phi);
    auto p01 = pt_fn(2.0 * PI / n_theta, 0.0);
    auto ax0 = axis_fn(0.0);
    double ax[3] = {p10[0] - p00[0], p10[1] - p00[1], p10[2] - p00[2]};
    double bx[3] = {p01[0] - p00[0], p01[1] - p00[1], p01[2] - p00[2]};
    double nx = ax[1] * bx[2] - ax[2] * bx[1];
    double ny = ax[2] * bx[0] - ax[0] * bx[2];
    double nz = ax[0] * bx[1] - ax[1] * bx[0];
    double rx = p00[0] - ax0[0], ry = p00[1] - ax0[1], rz = p00[2] - ax0[2];
    bool flip = (nx * rx + ny * ry + nz * rz) < 0.0;

    for (int ip = 0; ip < n_phi; ++ip) {
      int ipn = (ip + 1) % n_phi;
      for (int it = 0; it < n_theta; ++it) {
        int itn = (it + 1) % n_theta;
        auto v00 = grid[ip][it];
        auto v10 = grid[ipn][it];
        auto v11 = grid[ipn][itn];
        auto v01 = grid[ip][itn];
        if (!flip) {
          add_tri(surf, v00, v10, v11);
          add_tri(surf, v00, v11, v01);
        } else {
          add_tri(surf, v00, v11, v10);
          add_tri(surf, v00, v01, v11);
        }
      }
    }
  }

  void save(const fs::path& out_path) {
    for (const auto& [mat, vols] : mat_groups_) {
      moab::EntityHandle grp = 0;
      mb_.create_meshset(moab::MESHSET_SET, grp);
      set_opaque_tag(cat_tag_, grp, "Group");
      set_opaque_tag(name_tag_, grp, "mat:" + mat);
      int gid = next_grp_id_++;
      mb_.tag_set_data(id_tag_, &grp, 1, &gid);
      if (!vols.empty()) {
        mb_.add_entities(grp, vols.data(), static_cast<int>(vols.size()));
      }
    }
    fs::create_directories(out_path.parent_path());
    moab::ErrorCode rval = mb_.write_file(out_path.c_str());
    if (rval != moab::MB_SUCCESS) {
      throw std::runtime_error("MOAB failed writing: " + out_path.string());
    }
    std::cout << "Generated " << out_path.string()
              << " (" << (next_vol_id_ - 1) << " vols, "
              << (next_surf_id_ - 1) << " surfs, "
              << total_tris_ << " tris)\n";
  }

 private:
  void set_opaque_tag(moab::Tag tag, moab::EntityHandle h,
                      const std::string& s) {
    char buf[32] = {0};
    std::size_t n = std::min<std::size_t>(s.size(), 31);
    for (std::size_t i = 0; i < n; ++i) buf[i] = s[i];
    mb_.tag_set_data(tag, &h, 1, buf);
  }

  moab::Core mb_;
  moab::GeomTopoTool gtt_;
  moab::Tag geom_tag_, id_tag_, cat_tag_, name_tag_;
  int next_vol_id_ = 1;
  int next_surf_id_ = 1;
  int next_grp_id_ = 1;
  long long total_tris_ = 0;
  std::map<std::string, std::vector<moab::EntityHandle>> mat_groups_;
};

// -----------------------------------------------------------------------------
// 1. PWR 7x7 Fuel Assembly
// -----------------------------------------------------------------------------
void build_pwr_assembly(const fs::path& out_dir) {
  DagBuilder db;
  auto water = db.create_volume("water");
  auto steel = db.create_volume("steel");
  auto hall = db.create_volume("void");
  auto graveyard = db.create_volume("Graveyard");

  const double pitch = 1.26;
  const double half = 3.0 * pitch;  // 7x7 centered at [-3.78, +3.78]
  for (int ix = 0; ix < 7; ++ix) {
    for (int iy = 0; iy < 7; ++iy) {
      double cx = -half + ix * pitch;
      double cy = -half + iy * pitch;
      auto uo2 = db.create_volume("uo2");
      auto clad = db.create_volume("zircaloy");
      db.add_cylinder_surface(uo2, clad, cx, cy, -90.0, 90.0, 0.41, 90);
      db.add_cylinder_surface(clad, water, cx, cy, -92.0, 92.0, 0.475, 90);
    }
  }
  db.add_box_surface(water, steel, -10.0, -10.0, -100.0, 10.0, 10.0, 100.0);
  db.add_box_surface(steel, hall, -12.0, -12.0, -105.0, 12.0, 12.0, 105.0);
  db.add_box_surface(hall, graveyard, -15.0, -15.0, -110.0, 15.0, 15.0, 110.0);
  db.add_box_surface(graveyard, 0, -17.0, -17.0, -112.0, 17.0, 17.0, 112.0);
  db.save(out_dir / "fission/pwr_assembly.h5m");
}

// -----------------------------------------------------------------------------
// 2. ITER-scale D-Torus Tokamak Blanket
// -----------------------------------------------------------------------------
void build_tokamak_blanket(const fs::path& out_dir) {
  DagBuilder db;
  auto plasma = db.create_volume("void");
  auto fw = db.create_volume("tungsten");
  auto blanket = db.create_volume("lipb");
  auto shield = db.create_volume("steel");
  auto hall = db.create_volume("void");
  auto graveyard = db.create_volume("Graveyard");

  const double R0 = 620.0;
  const double a0 = 200.0;
  const double kappa = 1.70;
  const double delta = 0.33;

  auto axis_fn = [&](double phi) -> std::array<double, 3> {
    return {R0 * std::cos(phi), R0 * std::sin(phi), 0.0};
  };
  auto make_layer = [&](moab::EntityHandle fwd, moab::EntityHandle bwd,
                        double scale) {
    auto pt_fn = [=](double theta, double phi) -> std::array<double, 3> {
      double r_maj =
          R0 + scale * a0 * std::cos(theta + delta * std::sin(theta));
      double z = scale * kappa * a0 * std::sin(theta);
      return {r_maj * std::cos(phi), r_maj * std::sin(phi), z};
    };
    db.add_toroidal_surface(fwd, bwd, 160, 80, pt_fn, axis_fn);
  };

  make_layer(plasma, fw, 1.00);
  make_layer(fw, blanket, 1.05);
  make_layer(blanket, shield, 1.35);
  make_layer(shield, hall, 1.55);

  db.add_box_surface(hall, graveyard, -1200.0, -1200.0, -800.0, 1200.0, 1200.0,
                     800.0);
  db.add_box_surface(graveyard, 0, -1250.0, -1250.0, -850.0, 1250.0, 1250.0,
                     850.0);
  db.save(out_dir / "tokamak/tokamak_blanket.h5m");
}

// -----------------------------------------------------------------------------
// 3. Pebble-Bed HTGR Core (6x6x6 = 216 Pebbles)
// -----------------------------------------------------------------------------
void build_pebble_bed(const fs::path& out_dir) {
  DagBuilder db;
  auto helium = db.create_volume("helium");
  auto graphite = db.create_volume("graphite");
  auto hall = db.create_volume("void");
  auto graveyard = db.create_volume("Graveyard");

  const double pitch = 11.0;
  const double half = 2.5 * pitch;  // [-27.5, +27.5]
  for (int ix = 0; ix < 6; ++ix) {
    for (int iy = 0; iy < 6; ++iy) {
      for (int iz = 0; iz < 6; ++iz) {
        auto pebble = db.create_volume("uo2");
        db.add_sphere_surface(pebble, helium, -half + ix * pitch,
                              -half + iy * pitch, -half + iz * pitch, 3.0, 18,
                              24);
      }
    }
  }
  db.add_box_surface(helium, graphite, -38.0, -38.0, -38.0, 38.0, 38.0, 38.0);
  db.add_box_surface(graphite, hall, -46.0, -46.0, -46.0, 46.0, 46.0, 46.0);
  db.add_box_surface(hall, graveyard, -52.0, -52.0, -52.0, 52.0, 52.0, 52.0);
  db.add_box_surface(graveyard, 0, -55.0, -55.0, -55.0, 55.0, 55.0, 55.0);
  db.save(out_dir / "fission/pebble_bed.h5m");
}

// -----------------------------------------------------------------------------
// 4. 5-Period Twisted W7-X-style Stellarator Blanket (0% Analytic Surfaces!)
// -----------------------------------------------------------------------------
void build_stellarator_blanket(const fs::path& out_dir) {
  DagBuilder db;
  auto plasma = db.create_volume("void");
  auto fw = db.create_volume("tungsten");
  auto blanket = db.create_volume("lipb");
  auto shield = db.create_volume("steel");
  auto hall = db.create_volume("void");
  auto graveyard = db.create_volume("Graveyard");

  const double R0 = 550.0;
  const double helical_amp = 42.0;
  const int n_fp = 5;

  auto axis_fn = [=](double phi) -> std::array<double, 3> {
    double r_ax = R0 + helical_amp * std::cos(n_fp * phi);
    double z_ax = helical_amp * std::sin(n_fp * phi);
    return {r_ax * std::cos(phi), r_ax * std::sin(phi), z_ax};
  };

  auto make_layer = [&](moab::EntityHandle fwd, moab::EntityHandle bwd,
                        double scale) {
    auto pt_fn = [=](double theta, double phi) -> std::array<double, 3> {
      // Bean / elongated cross section rotating half-turn per field period
      double x_loc = 75.0 * std::cos(theta) + 14.0 * std::cos(2.0 * theta);
      double y_loc = 128.0 * std::sin(theta) - 14.0 * std::sin(2.0 * theta);
      // Integer multiples of phi ensure C^infinity continuity across phi = 2*PI -> 0
      double alpha = static_cast<double>(n_fp) * phi;
      double dR = scale * (x_loc * std::cos(alpha) - y_loc * std::sin(alpha));
      double dZ = scale * (x_loc * std::sin(alpha) + y_loc * std::cos(alpha));
      double R_maj = R0 + helical_amp * std::cos(n_fp * phi) + dR;
      double Z = helical_amp * std::sin(n_fp * phi) + dZ;
      return {R_maj * std::cos(phi), R_maj * std::sin(phi), Z};
    };
    db.add_toroidal_surface(fwd, bwd, 200, 60, pt_fn, axis_fn);
  };

  make_layer(plasma, fw, 0.70);
  make_layer(fw, blanket, 0.82);
  make_layer(blanket, shield, 1.08);
  make_layer(shield, hall, 1.25);

  db.add_box_surface(hall, graveyard, -900.0, -900.0, -350.0, 900.0, 900.0,
                     350.0);
  db.add_box_surface(graveyard, 0, -950.0, -950.0, -400.0, 950.0, 950.0,
                     400.0);
  db.save(out_dir / "tokamak/stellarator_blanket.h5m");
}

}  // namespace

int main(int argc, char** argv) {
  fs::path out_dir =
      argc > 1 ? fs::path(argv[1])
               : fs::path("suites/general_suite/models/generated");
  build_pwr_assembly(out_dir);
  build_tokamak_blanket(out_dir);
  build_pebble_bed(out_dir);
  build_stellarator_blanket(out_dir);
  return 0;
}
