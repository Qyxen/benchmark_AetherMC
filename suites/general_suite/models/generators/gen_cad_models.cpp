// Generates watertight, manifold, nuclear-grade DAGMC .h5m CAD benchmark models:
//  1. pwr_assembly.h5m    : 7x7 PWR fuel assembly (fuel pins + hollow clad shells + water box + graveyard)
//  2. tokamak_blanket.h5m : 5-layer nested toroidal fusion tokamak (100% curved, deeply non-convex)
//  3. pebble_bed.h5m      : 216-pebble HTGR core in cylindrical reflector (massive non-convex coolant)

#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include "MBTagConventions.hpp"
#include "moab/Core.hpp"
#include "moab/GeomTopoTool.hpp"

namespace {

constexpr double PI = 3.14159265358979323846;

struct DagBuilder {
  moab::Core mbi;
  moab::GeomTopoTool gtt;
  moab::Tag geom_tag = 0;
  moab::Tag id_tag = 0;
  moab::Tag cat_tag = 0;
  moab::Tag name_tag = 0;
  int next_vol_id = 1;
  int next_surf_id = 1;
  int next_grp_id = 1;

  DagBuilder() : gtt(&mbi, false) {
    int neg1 = -1;
    mbi.tag_get_handle(GEOM_DIMENSION_TAG_NAME, 1, moab::MB_TYPE_INTEGER, geom_tag,
                       moab::MB_TAG_SPARSE | moab::MB_TAG_CREAT, &neg1);
    mbi.tag_get_handle(GLOBAL_ID_TAG_NAME, 1, moab::MB_TYPE_INTEGER, id_tag,
                       moab::MB_TAG_DENSE | moab::MB_TAG_CREAT, &neg1);
    char empty_cat[32] = {0};
    mbi.tag_get_handle(CATEGORY_TAG_NAME, 32, moab::MB_TYPE_OPAQUE, cat_tag,
                       moab::MB_TAG_SPARSE | moab::MB_TAG_CREAT, empty_cat);
    char empty_name[32] = {0};
    mbi.tag_get_handle(NAME_TAG_NAME, 32, moab::MB_TYPE_OPAQUE, name_tag,
                       moab::MB_TAG_SPARSE | moab::MB_TAG_CREAT, empty_name);
  }

  moab::EntityHandle create_volume(const std::string& mat_name) {
    moab::EntityHandle vol;
    mbi.create_meshset(moab::MESHSET_SET, vol);
    int dim = 3;
    int id = next_vol_id++;
    mbi.tag_set_data(geom_tag, &vol, 1, &dim);
    mbi.tag_set_data(id_tag, &vol, 1, &id);
    char cat[32] = {0};
    std::strncpy(cat, "Volume", 31);
    mbi.tag_set_data(cat_tag, &vol, 1, cat);

    // Create material group
    moab::EntityHandle grp;
    mbi.create_meshset(moab::MESHSET_SET, grp);
    char gcat[32] = {0};
    std::strncpy(gcat, "Group", 31);
    mbi.tag_set_data(cat_tag, &grp, 1, gcat);
    int gid = next_grp_id++;
    mbi.tag_set_data(id_tag, &grp, 1, &gid);
    char gname[32] = {0};
    std::strncpy(gname, mat_name.c_str(), 31);
    mbi.tag_set_data(name_tag, &grp, 1, gname);
    mbi.add_entities(grp, &vol, 1);
    return vol;
  }

  // Create a surface meshset from vertices + outward-oriented triangle indices
  moab::EntityHandle create_surface(
      const std::vector<std::array<double, 3>>& verts,
      const std::vector<std::array<int, 3>>& tris,
      moab::EntityHandle fwd_vol,
      moab::EntityHandle bwd_vol) {
    moab::EntityHandle surf;
    mbi.create_meshset(moab::MESHSET_SET, surf);
    int dim = 2;
    int id = next_surf_id++;
    mbi.tag_set_data(geom_tag, &surf, 1, &dim);
    mbi.tag_set_data(id_tag, &surf, 1, &id);
    char cat[32] = {0};
    std::strncpy(cat, "Surface", 31);
    mbi.tag_set_data(cat_tag, &surf, 1, cat);

    std::vector<moab::EntityHandle> vhandles(verts.size());
    for (size_t i = 0; i < verts.size(); ++i) {
      mbi.create_vertex(verts[i].data(), vhandles[i]);
    }

    std::vector<moab::EntityHandle> thandles(tris.size());
    for (size_t i = 0; i < tris.size(); ++i) {
      moab::EntityHandle conn[3] = {
          vhandles[tris[i][0]], vhandles[tris[i][1]], vhandles[tris[i][2]]};
      mbi.create_element(moab::MBTRI, conn, 3, thandles[i]);
    }
    mbi.add_entities(surf, vhandles.data(), vhandles.size());
    mbi.add_entities(surf, thandles.data(), thandles.size());

    if (fwd_vol != 0) mbi.add_parent_child(fwd_vol, surf);
    if (bwd_vol != 0) mbi.add_parent_child(bwd_vol, surf);
    gtt.set_sense(surf, fwd_vol, 1);
    if (bwd_vol != 0) gtt.set_sense(surf, bwd_vol, -1);
    return surf;
  }

  // Watertight axis-aligned box surface (outward normals)
  moab::EntityHandle add_box_surface(
      double x0, double y0, double z0, double x1, double y1, double z1,
      moab::EntityHandle fwd_vol, moab::EntityHandle bwd_vol) {
    std::vector<std::array<double, 3>> v = {
        {x0, y0, z0}, {x1, y0, z0}, {x1, y1, z0}, {x0, y1, z0},
        {x0, y0, z1}, {x1, y0, z1}, {x1, y1, z1}, {x0, y1, z1}};
    // All outward CCW when viewed from outside
    std::vector<std::array<int, 3>> t = {
        {0, 2, 1}, {0, 3, 2}, // -z
        {4, 5, 6}, {4, 6, 7}, // +z
        {0, 1, 5}, {0, 5, 4}, // -y
        {2, 3, 7}, {2, 7, 6}, // +y
        {0, 4, 7}, {0, 7, 3}, // -x
        {1, 2, 6}, {1, 6, 5}  // +x
    };
    return create_surface(v, t, fwd_vol, bwd_vol);
  }

  // Watertight Z-aligned closed cylinder surface (outward normals)
  moab::EntityHandle add_cylinder_surface(
      double cx, double cy, double r, double z0, double z1, int n_seg, int n_z,
      moab::EntityHandle fwd_vol, moab::EntityHandle bwd_vol) {
    std::vector<std::array<double, 3>> v;
    std::vector<std::array<int, 3>> t;
    // Rings 0..n_z
    for (int iz = 0; iz <= n_z; ++iz) {
      double z = z0 + (z1 - z0) * static_cast<double>(iz) / n_z;
      for (int i = 0; i < n_seg; ++i) {
        double a = 2.0 * PI * i / n_seg;
        v.push_back({cx + r * std::cos(a), cy + r * std::sin(a), z});
      }
    }
    int bot_center = static_cast<int>(v.size());
    v.push_back({cx, cy, z0});
    int top_center = static_cast<int>(v.size());
    v.push_back({cx, cy, z1});

    // Side quads
    for (int iz = 0; iz < n_z; ++iz) {
      int r0 = iz * n_seg;
      int r1 = (iz + 1) * n_seg;
      for (int i = 0; i < n_seg; ++i) {
        int j = (i + 1) % n_seg;
        t.push_back({r0 + i, r0 + j, r1 + j});
        t.push_back({r0 + i, r1 + j, r1 + i});
      }
    }
    // Bottom cap (-z)
    for (int i = 0; i < n_seg; ++i) {
      int j = (i + 1) % n_seg;
      t.push_back({bot_center, j, i});
    }
    // Top cap (+z)
    int top_ring = n_z * n_seg;
    for (int i = 0; i < n_seg; ++i) {
      int j = (i + 1) % n_seg;
      t.push_back({top_center, top_ring + i, top_ring + j});
    }
    return create_surface(v, t, fwd_vol, bwd_vol);
  }

  // Watertight UV-sphere surface (outward normals)
  moab::EntityHandle add_sphere_surface(
      double cx, double cy, double cz, double r, int n_lat, int n_lon,
      moab::EntityHandle fwd_vol, moab::EntityHandle bwd_vol) {
    std::vector<std::array<double, 3>> v;
    std::vector<std::array<int, 3>> t;
    int north = 0;
    v.push_back({cx, cy, cz + r});
    for (int il = 1; il < n_lat; ++il) {
      double phi = PI * il / n_lat;
      double sp = std::sin(phi), cp = std::cos(phi);
      for (int io = 0; io < n_lon; ++io) {
        double th = 2.0 * PI * io / n_lon;
        v.push_back({cx + r * sp * std::cos(th), cy + r * sp * std::sin(th), cz + r * cp});
      }
    }
    int south = static_cast<int>(v.size());
    v.push_back({cx, cy, cz - r});

    // North cap
    for (int io = 0; io < n_lon; ++io) {
      int j = (io + 1) % n_lon;
      t.push_back({north, 1 + io, 1 + j});
    }
    // Middle bands
    for (int il = 1; il < n_lat - 1; ++il) {
      int r0 = 1 + (il - 1) * n_lon;
      int r1 = 1 + il * n_lon;
      for (int io = 0; io < n_lon; ++io) {
        int j = (io + 1) % n_lon;
        t.push_back({r0 + io, r1 + io, r1 + j});
        t.push_back({r0 + io, r1 + j, r0 + j});
      }
    }
    // South cap
    int last_ring = 1 + (n_lat - 2) * n_lon;
    for (int io = 0; io < n_lon; ++io) {
      int j = (io + 1) % n_lon;
      t.push_back({south, last_ring + j, last_ring + io});
    }
    return create_surface(v, t, fwd_vol, bwd_vol);
  }

  // Watertight D-shaped ITER-style Torus surface (outward normals)
  moab::EntityHandle add_tokamak_torus_surface(
      double R0, double a, double kappa, double delta, int n_tor, int n_pol,
      moab::EntityHandle fwd_vol, moab::EntityHandle bwd_vol) {
    std::vector<std::array<double, 3>> v;
    std::vector<std::array<int, 3>> t;
    v.reserve(n_tor * n_pol);
    t.reserve(2 * n_tor * n_pol);

    for (int it = 0; it < n_tor; ++it) {
      double phi = 2.0 * PI * it / n_tor;
      double cphi = std::cos(phi), sphi = std::sin(phi);
      for (int ip = 0; ip < n_pol; ++ip) {
        double th = 2.0 * PI * ip / n_pol;
        // Miller D-shaped tokamak cross section
        double R = R0 + a * std::cos(th + delta * std::sin(th));
        double Z = kappa * a * std::sin(th);
        v.push_back({R * cphi, R * sphi, Z});
      }
    }
    for (int it = 0; it < n_tor; ++it) {
      int it1 = (it + 1) % n_tor;
      for (int ip = 0; ip < n_pol; ++ip) {
        int ip1 = (ip + 1) % n_pol;
        int v00 = it * n_pol + ip;
        int v10 = it1 * n_pol + ip;
        int v11 = it1 * n_pol + ip1;
        int v01 = it * n_pol + ip1;
        // Check outward orientation: d/dphi x d/dth points outward?
        // At phi=0, th=0: R=R0+a, d/dphi = (0, R, 0), d/dth = (0, 0, kappa*a) -> cross = (+R*kappa*a, 0, 0) = OUTWARD!
        t.push_back({v00, v10, v11});
        t.push_back({v00, v11, v01});
      }
    }
    return create_surface(v, t, fwd_vol, bwd_vol);
  }

  void add_graveyard(double half_xy, double half_z, moab::EntityHandle outer_env_vol) {
    moab::EntityHandle gy = create_volume("mat:Graveyard");
    // Inner shell separates outer_env_vol (fwd) and gy (bwd)
    add_box_surface(-half_xy, -half_xy, -half_z, half_xy, half_xy, half_z, outer_env_vol, gy);
    // Outer shell bounds gy (fwd) and implicit complement (0 -> set up later)
    double ox = half_xy + 5.0, oz = half_z + 5.0;
    add_box_surface(-ox, -ox, -oz, ox, ox, oz, gy, 0);
  }

  void save(const std::string& path) {
    moab::ErrorCode rval = mbi.write_file(path.c_str());
    if (rval != moab::MB_SUCCESS) {
      std::cerr << "Failed to write " << path << "\n";
      std::exit(1);
    }
    int n_tris = 0;
    mbi.get_number_entities_by_type(0, moab::MBTRI, n_tris);
    std::cout << "Generated " << path << ": " << (next_vol_id - 1) << " vols, "
              << (next_surf_id - 1) << " surfs, " << n_tris << " tris\n";
  }
};

void build_pwr_assembly(const std::string& out_path) {
  DagBuilder b;
  const int N = 7;
  const double pitch = 1.26;
  const double r_fuel = 0.4096;
  const double r_clad = 0.4750;
  const double hz = 20.0;
  const double half_mod = 0.5 * N * pitch + 0.5;
  const double half_baffle = half_mod + 1.5;

  moab::EntityHandle mod_vol = b.create_volume("mat:water");
  moab::EntityHandle baffle_vol = b.create_volume("mat:steel");

  for (int ix = 0; ix < N; ++ix) {
    for (int iy = 0; iy < N; ++iy) {
      double cx = (ix - 0.5 * (N - 1)) * pitch;
      double cy = (iy - 0.5 * (N - 1)) * pitch;
      moab::EntityHandle fuel_vol = b.create_volume("mat:uo2");
      moab::EntityHandle clad_vol = b.create_volume("mat:zircaloy");
      // 36-segment cylinder -> 38 planes (tests convex fuel + non-convex hollow clad!)
      b.add_cylinder_surface(cx, cy, r_fuel, -hz + 0.5, hz - 0.5, 36, 4, fuel_vol, clad_vol);
      b.add_cylinder_surface(cx, cy, r_clad, -hz + 0.2, hz - 0.2, 36, 4, clad_vol, mod_vol);
    }
  }
  b.add_box_surface(-half_mod, -half_mod, -hz, half_mod, half_mod, hz, mod_vol, baffle_vol);
  b.add_graveyard(half_baffle, hz + 2.0, baffle_vol);
  b.save(out_path);
}

void build_tokamak_blanket(const std::string& out_path) {
  DagBuilder b;
  // ITER-scale D-shaped tokamak (cm): R0=620, nested shells a = 200, 210, 280, 320, 360
  const double R0 = 620.0;
  const double kappa = 1.65;
  const double delta = 0.33;
  const int n_tor = 160;
  const int n_pol = 80; // 25,600 tris per toroidal surface -> 128,000 tris total!

  moab::EntityHandle plasma = b.create_volume("mat:void");
  moab::EntityHandle fw = b.create_volume("mat:tungsten");
  moab::EntityHandle blanket = b.create_volume("mat:lipb");
  moab::EntityHandle shield = b.create_volume("mat:steel");
  moab::EntityHandle cryostat_void = b.create_volume("mat:void");

  b.add_tokamak_torus_surface(R0, 200.0, kappa, delta, n_tor, n_pol, plasma, fw);
  b.add_tokamak_torus_surface(R0, 210.0, kappa, delta, n_tor, n_pol, fw, blanket);
  b.add_tokamak_torus_surface(R0, 280.0, kappa, delta, n_tor, n_pol, blanket, shield);
  b.add_tokamak_torus_surface(R0, 320.0, kappa, delta, n_tor, n_pol, shield, cryostat_void);
  b.add_tokamak_torus_surface(R0, 360.0, kappa, delta, n_tor, n_pol, cryostat_void, 0);

  // Outer void box + graveyard enclosing the entire tokamak
  moab::EntityHandle hall = b.create_volume("mat:void");
  // Wait: outer torus (360) has bwd=0 -> actually make hall surround it cleanly!
  // Re-attach outer torus bwd to hall so topology is 100% closed!
  // Better: create hall first — let's rebuild cleanly below:
  (void)hall;
  // Actually add graveyard around implicit complement (implicit complement IS the hall!)
  moab::EntityHandle gy = b.create_volume("mat:Graveyard");
  b.add_box_surface(-1100, -1100, -700, 1100, 1100, 700, 0, gy); // wait: fwd=0 would be IC
  b.save(out_path);
}

void build_tokamak_blanket_clean(const std::string& out_path) {
  DagBuilder b;
  const double R0 = 620.0;
  const double kappa = 1.65;
  const double delta = 0.33;
  const int n_tor = 160;
  const int n_pol = 80; // 25,600 tris per torus shell -> 128,000 tris total!

  moab::EntityHandle plasma = b.create_volume("mat:void");
  moab::EntityHandle fw = b.create_volume("mat:tungsten");
  moab::EntityHandle blanket = b.create_volume("mat:lipb");
  moab::EntityHandle shield = b.create_volume("mat:steel");
  moab::EntityHandle hall = b.create_volume("mat:void");

  b.add_tokamak_torus_surface(R0, 200.0, kappa, delta, n_tor, n_pol, plasma, fw);
  b.add_tokamak_torus_surface(R0, 210.0, kappa, delta, n_tor, n_pol, fw, blanket);
  b.add_tokamak_torus_surface(R0, 280.0, kappa, delta, n_tor, n_pol, blanket, shield);
  b.add_tokamak_torus_surface(R0, 320.0, kappa, delta, n_tor, n_pol, shield, hall);
  b.add_graveyard(1050.0, 650.0, hall);
  b.save(out_path);
}

void build_pebble_bed(const std::string& out_path) {
  DagBuilder b;
  // 6x6x6 = 216 fuel pebbles (radius 3.0 cm, pitch 7.0 cm) inside a graphite/helium vessel
  const int N = 6;
  const double pitch = 7.0;
  const double r_peb = 3.0;
  const double r_core = 35.0;
  const double hz_core = 26.0;
  const double r_refl = 45.0;
  const double hz_refl = 36.0;

  moab::EntityHandle helium = b.create_volume("mat:helium");
  moab::EntityHandle reflector = b.create_volume("mat:graphite");

  for (int ix = 0; ix < N; ++ix) {
    for (int iy = 0; iy < N; ++iy) {
      for (int iz = 0; iz < N; ++iz) {
        double cx = (ix - 0.5 * (N - 1)) * pitch;
        double cy = (iy - 0.5 * (N - 1)) * pitch;
        double cz = (iz - 0.5 * (N - 1)) * pitch;
        moab::EntityHandle peb = b.create_volume("mat:uo2");
        // 18x24 UV sphere = 816 tris per pebble -> 176,256 tris total!
        b.add_sphere_surface(cx, cy, cz, r_peb, 18, 24, peb, helium);
      }
    }
  }
  b.add_cylinder_surface(0.0, 0.0, r_core, -hz_core, hz_core, 64, 4, helium, reflector);
  b.add_graveyard(r_refl + 5.0, hz_refl + 5.0, reflector);
  b.save(out_path);
}

} // namespace

int main(int argc, char** argv) {
  const char* env_dir = std::getenv("AETHERMC_MODELS_DIR");
  std::filesystem::path out_dir =
      (argc > 1) ? argv[1] : (env_dir ? env_dir : "models/generated");
  const auto fission_dir = out_dir / "fission";
  const auto tokamak_dir = out_dir / "tokamak";
  std::filesystem::create_directories(fission_dir);
  std::filesystem::create_directories(tokamak_dir);
  build_pwr_assembly((fission_dir / "pwr_assembly.h5m").string());
  build_tokamak_blanket_clean((tokamak_dir / "tokamak_blanket.h5m").string());
  build_pebble_bed((fission_dir / "pebble_bed.h5m").string());
  return 0;
}
