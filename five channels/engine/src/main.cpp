// cdt4 -- command line.
//
//   cdt4 run <config.json>                 run a chain (see run.hpp for the config keys)
//   cdt4 born <config.json>                run a chain under the Born-record measure (born.hpp)
//   cdt4 audit <checkpoint> [--links]      independent verification report (JSON on stdout)
//   cdt4 selftest <checkpoint> [n]         forward/reverse test of every move type at n sites each
//   cdt4 convert <in> <out>                rewrite a checkpoint (.json <-> .json.gz)
#include <chrono>
#include <cstring>
#include <iostream>

#include "checks.hpp"
#include "checkpoint.hpp"
#include "run.hpp"
#include "born.hpp"

using namespace cdt;

namespace {

ojson audit_json(const Triangulation& T, bool links) {
  const auto t0 = std::chrono::steady_clock::now();
  VerifyReport vr = verify(T, links);
  FoliationReport fr = causal_slice_report(T);
  ojson hist = ojson::object();
  for (auto& kv : fr.incidence_hist) hist[std::to_string(kv.first)] = kv.second;
  const auto& g = vr.gluing;
  return {{"N4", T.N4()}, {"N0", T.N0()}, {"N41", T.n41}, {"N32", T.n32}, {"N_other", T.nother},
          {"verify_ok", vr.ok}, {"ok_gluing_only", vr.ok_gluing_only},
          {"gluing", {{"N4", g.N4}, {"n_tets", g.glued_slots / 2}, {"all_faces_glued", g.all_faces_glued},
                      {"bad_neighbor_pointers", g.bad_neighbor_pointers}, {"tadpoles", g.tadpoles},
                      {"self_energy_pairs", g.self_energy_pairs}, {"connected", g.connected},
                      {"face_vertex_mismatch", g.face_vertex_mismatch}, {"dup_pentachora", g.dup_pentachora},
                      {"degenerate_pentachora", g.degenerate_pentachora}, {"is_simplicial", g.is_simplicial}}},
          {"type_counts", {vr.types[0], vr.types[1], vr.types[2]}},
          {"running_counts_match", vr.running_counts_match},
          {"f_vector", {vr.f_vector[0], vr.f_vector[1], vr.f_vector[2], vr.f_vector[3], vr.f_vector[4]}},
          {"euler_char", vr.euler_char}, {"links_checked", vr.links_checked},
          {"link_failures", vr.links_checked ? ojson(vr.link_failures) : ojson()},
          {"foliation_slice_defects", fr.bad_triangles}, {"slice_triangle_incidence", hist},
          {"same_side_tetrahedra", fr.same_side}, {"volume_profile", volume_profile(T)},
          {"max_vertex_order", T.max_vertex_order()},
          {"seconds", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()}};
}

int cmd_selftest(const std::string& path, int sites) {
  Triangulation T;
  json meta, extra;
  EngineState eng;
  load_checkpoint(path, T, meta, extra, eng);
  const VerifyReport v0 = verify(T, false);
  ojson out = ojson::object();
  bool all_ok = true;
  std::vector<int32_t> news;
  for (int m = 0; m < 7; ++m) {
    int tried = 0, done = 0, failures = 0;
    for (size_t idx = 0; idx < T.pent_bag.items.size() && done < sites; ++idx) {
      const int32_t P = T.pent_bag.items[(idx * 7919) % T.pent_bag.items.size()];
      if (!T.alive(P)) continue;
      const P5 vs = T.pv[P];
      Undo u;
      bool ok = false;
      ++tried;
      switch (static_cast<Move>(m)) {
        case Move::M24: {
          for (int drop = 0; drop < 5 && !ok; ++drop) {
            int32_t f[4];
            int k = 0;
            for (int i = 0; i < 5; ++i) if (i != drop) f[k++] = vs[i];
            ok = T.apply_24(P, f, news);
            if (ok) {
              int32_t ef[2], ne = 0;
              for (int i = 0; i < 5 && ne < 2; ++i) {
                const int32_t v = T.pv[news[0]][i];
                if (T.contains(news[1], v) && T.contains(news[2], v) && T.contains(news[3], v)) ef[ne++] = v;
              }
              T.sort_by_key(ef, 2);
              u.type = Move::M42; u.a = ef[0]; u.b = ef[1];
            }
          }
          break;
        }
        case Move::M42: {
          for (int i = 0; i < 5 && !ok; ++i)
            for (int j = i + 1; j < 5 && !ok; ++j) {
              ok = T.apply_42(vs[i], vs[j], news);
              if (ok) {
                u.type = Move::M24; u.a = news[0];
                int n = 0;
                for (int q = 0; q < 5; ++q) if (T.contains(news[1], T.pv[news[0]][q])) u.vs[n++] = T.pv[news[0]][q];
                u.n = n;
              }
            }
          break;
        }
        case Move::M28: {
          for (int drop = 0; drop < 5 && !ok; ++drop) {
            int32_t f[4];
            int k = 0;
            for (int i = 0; i < 5; ++i) if (i != drop) f[k++] = vs[i];
            if (T.vtime[f[0]] != T.vtime[f[1]] || T.vtime[f[0]] != T.vtime[f[2]] || T.vtime[f[0]] != T.vtime[f[3]]) continue;
            int32_t x;
            ok = T.apply_28(P, f, news, x);
            if (ok) { u.type = Move::M82; u.a = x; }
          }
          break;
        }
        case Move::M82: {
          for (int i = 0; i < 5 && !ok; ++i) {
            ok = T.apply_82(vs[i], news);
            if (ok) {
              u.type = Move::M28; u.a = news[0];
              int n = 0;
              for (int q = 0; q < 5; ++q) if (T.contains(news[1], T.pv[news[0]][q])) u.vs[n++] = T.pv[news[0]][q];
              u.n = n;
            }
          }
          break;
        }
        case Move::M33:
        case Move::M46: {
          for (int i = 0; i < 5 && !ok; ++i)
            for (int j = i + 1; j < 5 && !ok; ++j)
              for (int k = j + 1; k < 5 && !ok; ++k) {
                int32_t tri[3] = {vs[i], vs[j], vs[k]};
                if (m == (int)Move::M33) {
                  int32_t d[3];
                  ok = T.apply_33(P, tri, news, d);
                  if (ok) { u.type = Move::M33; u.a = news[0]; u.vs[0] = d[0]; u.vs[1] = d[1]; u.vs[2] = d[2]; u.n = 3; }
                } else {
                  if (T.vtime[tri[0]] != T.vtime[tri[1]] || T.vtime[tri[0]] != T.vtime[tri[2]]) continue;
                  int32_t a, b;
                  ok = T.apply_46(P, tri, news, a, b);
                  if (ok) { u.type = Move::M64; u.a = a; u.b = b; }
                }
              }
          break;
        }
        case Move::M64: {
          for (int i = 0; i < 5 && !ok; ++i)
            for (int j = i + 1; j < 5 && !ok; ++j) {
              if (T.vtime[vs[i]] != T.vtime[vs[j]]) continue;
              int32_t e[2] = {vs[i], vs[j]};
              T.sort_by_key(e, 2);
              int32_t tri[3];
              ok = T.apply_64(e[0], e[1], news, tri);
              if (ok) { u.type = Move::M46; u.a = news[0]; u.vs[0] = tri[0]; u.vs[1] = tri[1]; u.vs[2] = tri[2]; u.n = 3; }
            }
          break;
        }
      }
      if (!ok) continue;
      const VerifyReport v1 = verify(T, false);
      if (!v1.ok) ++failures;
      if (!T.apply_undo(u)) { ++failures; break; }
      const VerifyReport v2 = verify(T, false);
      bool same = v2.ok;
      for (int i = 0; i < 5; ++i) same = same && v2.f_vector[i] == v0.f_vector[i];
      for (int i = 0; i < 3; ++i) same = same && v2.types[i] == v0.types[i];
      if (!same) ++failures;
      ++done;
    }
    out[kMoveNames[m]] = {{"sites_tested", done}, {"pentachora_scanned", tried}, {"failures", failures}};
    if (failures || done == 0) all_ok = false;
  }
  const VerifyReport vf = verify(T, true);
  out["final_full_verify_ok"] = vf.ok;
  out["final_link_failures"] = vf.link_failures;
  out["pass"] = all_ok && vf.ok;
  std::cout << out.dump(1) << std::endl;
  return out["pass"].get<bool>() ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 2) {
      std::cerr << "usage: cdt4 run <config.json> | audit <ckpt> [--links] | selftest <ckpt> [n] | convert <in> <out>\n";
      return 2;
    }
    const std::string cmd = argv[1];
    if (cmd == "born" && argc >= 3) return run_born(argv[2]);
    if (cmd == "run" && argc >= 3) {
      const ojson j = ojson::parse(read_text(argv[2]));
      const RunConfig cfg = RunConfig::from_json(j);
      const RunResult r = run_chain(cfg);
      return (r.status == "complete" || r.status == "paused") ? 0 : 3;
    }
    if (cmd == "audit" && argc >= 3) {
      bool links = false;
      for (int i = 3; i < argc; ++i) if (std::strcmp(argv[i], "--links") == 0) links = true;
      Triangulation T;
      json meta, extra;
      EngineState eng;
      load_checkpoint(argv[2], T, meta, extra, eng);
      const ojson rep = audit_json(T, links);
      std::cout << rep.dump(1) << std::endl;
      const bool good = rep["verify_ok"].get<bool>() && rep["foliation_slice_defects"].get<int64_t>() == 0 &&
                        rep["same_side_tetrahedra"].get<int64_t>() == 0;
      return good ? 0 : 1;
    }
    if (cmd == "selftest" && argc >= 3) return cmd_selftest(argv[2], argc >= 4 ? std::atoi(argv[3]) : 20);
    if (cmd == "convert" && argc >= 4) {
      Triangulation T;
      json meta, extra;
      EngineState eng;
      load_checkpoint(argv[2], T, meta, extra, eng);
      save_checkpoint(argv[3], T, meta, extra, eng);
      return 0;
    }
    std::cerr << "unknown command\n";
    return 2;
  } catch (const std::exception& e) {
    std::cerr << "cdt4 error: " << e.what() << "\n";
    return 4;
  }
}
