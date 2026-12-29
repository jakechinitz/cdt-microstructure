// cdt4 -- Born-record measure driver (port of born_run.py). See born.hpp for the rule.
//
// Config keys (JSON):
//   couplings: k0, Delta, k4 (start value), eps, target_N41        (as cdt4 run)
//   input, output, seed, reseed, sweeps | to_sweep, strictness, causal
//   eta (default 0.0298668443935), lam_strict (default 50), segment (40), gain (0.5)
//   feedback (true): k4 pin feedback on/off
//   profile_log: per-sweep JSON lines {sw, n41, n32, n0, maxdeg, prof} (the Python PROFILE_LOG format)
//   k4_log: csv "sweep,k4,segment_mean_residual" written at each feedback step
//   stats_json: move statistics {"a->b": [proposed, admissible, accepted]}, rewritten every 50 sweeps
//   log: JSON lines for start/audit/end events
//   checkpoint_every (200), audit_every (200), links_every (0), born_audit_every (200)
//   stop_file, wall_budget_s
//
// Fast-mode kernel: the Metropolis draw on the count-based action change is made before the surgery
// (as in cdt4 fast mode); a passed move is applied, filtered, then gated. Filters and gate are
// deterministic functions of the state and the site, so the product kernel equals the Python order
// (surgery, filters, gate, Metropolis).
#include "born.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "checks.hpp"
#include "checkpoint.hpp"
#include "run.hpp"

namespace cdt {
namespace {

volatile std::sig_atomic_t g_stop_b = 0;
void on_sig(int) { g_stop_b = 1; }

struct K3 {
  uint64_t a, b, c;
  bool operator==(const K3& o) const { return a == o.a && b == o.b && c == o.c; }
  bool operator<(const K3& o) const { return a != o.a ? a < o.a : (b != o.b ? b < o.b : c < o.c); }
};
struct K4 {
  uint64_t v[4];
  bool operator==(const K4& o) const { return v[0] == o.v[0] && v[1] == o.v[1] && v[2] == o.v[2] && v[3] == o.v[3]; }
  bool operator<(const K4& o) const {
    for (int i = 0; i < 4; ++i)
      if (v[i] != o.v[i]) return v[i] < o.v[i];
    return false;
  }
};
inline uint64_t mix(uint64_t x) {
  x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
  return x;
}
struct H3 { size_t operator()(const K3& k) const { return mix(k.a * 0x9E3779B97F4A7C15ULL ^ mix(k.b + 0x1234567ULL) ^ mix(k.c * 31 + 7)); } };
struct H4 {
  size_t operator()(const K4& k) const {
    return mix(k.v[0] * 0x9E3779B97F4A7C15ULL ^ mix(k.v[1] + 0x1234567ULL) ^ mix(k.v[2] * 31 + 7) ^ mix(k.v[3] * 131 + 11));
  }
};

K3 make3(uint64_t x, uint64_t y, uint64_t z) {
  if (x > y) std::swap(x, y);
  if (y > z) std::swap(y, z);
  if (x > y) std::swap(x, y);
  return {x, y, z};
}
// Python tris_of: combinations(sorted(tet), 3) in lexicographic order
void tris_of(const K4& t, K3 out[4]) {
  out[0] = {t.v[0], t.v[1], t.v[2]};
  out[1] = {t.v[0], t.v[1], t.v[3]};
  out[2] = {t.v[0], t.v[2], t.v[3]};
  out[3] = {t.v[1], t.v[2], t.v[3]};
}

// The spatial tetrahedron of a pentachoron: its 4 same-time vertices (as vertex keys, sorted), or
// false for (3,2)-type pentachora.
bool spatial_tet(const Triangulation& T, int32_t p, K4& out) {
  const P5& vs = T.pv[p];
  int t[5];
  for (int i = 0; i < 5; ++i) t[i] = T.vtime[vs[i]];
  for (int i = 0; i < 2; ++i) {   // the majority time appears at index 0 or 1
    int c = 0;
    for (int j = 0; j < 5; ++j) c += (t[j] == t[i]);
    if (c == 4) {
      int n = 0;
      for (int j = 0; j < 5; ++j)
        if (t[j] == t[i]) out.v[n++] = T.vkey[vs[j]];
      std::sort(out.v, out.v + 4);
      return true;
    }
  }
  return false;
}

struct Born {
  double eta = 0.0298668443935, lam = 50.0;
  std::vector<double> E, W;   // index l0*343 + l1*49 + l2*7 + l3, l = m + 3
  std::unordered_map<K3, uint8_t, H3> lab;
  std::unordered_map<K4, int, H4> tc;  // spatial tet -> number of (4,1)/(1,4) pentachora containing it
  std::vector<K4> removed;
  bool collecting = false;
  std::map<std::pair<int, int>, std::array<int64_t, 4>> stats;  // (gone, new) -> proposed, admissible, accepted, z-rejected
  std::vector<double> wbuf;
  bool zratio = false;     // native measure: accept with min(1, (Z_new/Z_old) e^{-c dn}) (GLUING_PRINCIPLE.md)
  double zratio_c = 0.0;   // per-cell centering constant c = -beta mu_cap
  int64_t zrejects = 0;

  void tables() {
    E.assign(2401, 0.0);
    W.assign(2401, 0.0);
    for (int i = 0; i < 2401; ++i) {
      int l[4] = {i / 343, (i / 49) % 7, (i / 7) % 7, i % 7};
      double S = 0, Sig = 0;
      int coll = 0;
      for (int a = 0; a < 4; ++a) {
        const int m = l[a] - 3;
        S += m;
        Sig += m * m;
        for (int b = a + 1; b < 4; ++b) coll += (l[a] == l[b]);
      }
      const double K2 = 48.0 - (S * S - Sig) / 3.0;
      E[i] = eta * K2 + lam * coll;
      W[i] = coll == 0 ? std::exp(-eta * K2) : 0.0;
    }
  }
  static int idx(int a, int b, int c, int d) { return a * 343 + b * 49 + c * 7 + d; }

  // From scratch: tet counts; labels for live triangles (fresh uniform labels where missing, as
  // FaceLabels.ensure); stale labels pruned.
  void rebuild(const Triangulation& T, Rng& rng) {
    tc.clear();
    K4 k;
    for (int32_t p : T.pent_bag.items)
      if (spatial_tet(T, p, k)) ++tc[k];
    std::unordered_set<K3, H3> live;
    std::vector<K3> order;
    for (auto& kv : tc) {
      K3 tr[4];
      tris_of(kv.first, tr);
      for (auto& x : tr)
        if (live.insert(x).second) order.push_back(x);
    }
    std::sort(order.begin(), order.end());
    for (auto& x : order)
      if (!lab.count(x)) lab[x] = static_cast<uint8_t>(rng.integers(7));
    for (auto it = lab.begin(); it != lab.end();) {
      if (!live.count(it->first)) it = lab.erase(it);
      else ++it;
    }
  }

  // Gate and commit for an applied, filter-passed move. Returns false if no injective filling
  // exists (the caller undoes the move).
  bool gate_commit(const Triangulation& T, const std::vector<int32_t>& news, Rng& rng) {
    std::unordered_map<K4, int, H4> d;
    for (auto& r : removed) --d[r];
    K4 k;
    for (int32_t p : news)
      if (spatial_tet(T, p, k)) ++d[k];
    std::vector<K4> net_new, net_gone;
    for (auto& kv : d) {
      auto it = tc.find(kv.first);
      const int before = it == tc.end() ? 0 : it->second;
      const int after = before + kv.second;
      if (after < 0) {
        std::cerr << "neg: before=" << before << " delta=" << kv.second << " removed=" << removed.size() << " news=" << news.size() << " tet=" << kv.first.v[0] << "," << kv.first.v[1] << "," << kv.first.v[2] << "," << kv.first.v[3] << std::endl;
        throw std::logic_error("born: negative tet count");
      }
      if (before == 0 && after > 0) net_new.push_back(kv.first);
      if (before > 0 && after == 0) net_gone.push_back(kv.first);
    }
    auto commit_counts = [&]() {
      for (auto& kv : d) {
        if (kv.second == 0) continue;
        int& c = tc[kv.first];
        c += kv.second;
        if (c == 0) tc.erase(kv.first);
      }
    };
    if (net_new.empty() && net_gone.empty()) {
      commit_counts();
      return true;
    }
    std::sort(net_new.begin(), net_new.end());
    std::sort(net_gone.begin(), net_gone.end());
    auto& st = stats[{(int)net_gone.size(), (int)net_new.size()}];
    ++st[0];
    std::unordered_set<K3, H3> tris_gone, tris_new;
    for (auto& t : net_gone) { K3 tr[4]; tris_of(t, tr); for (auto& x : tr) tris_gone.insert(x); }
    std::vector<K3> interior;
    for (auto& t : net_new) {
      K3 tr[4];
      tris_of(t, tr);
      for (auto& x : tr)
        if (tris_new.insert(x).second && !tris_gone.count(x)) interior.push_back(x);
    }
    std::sort(interior.begin(), interior.end());
    const int ki = static_cast<int>(interior.size());
    if (ki > 7) throw std::logic_error("born: more than 7 interior triangles");
    // per new tet: for each face, interior index (>= 0) or -(boundary label + 1)
    std::vector<std::array<int, 4>> rows;
    for (auto& t : net_new) {
      K3 tr[4];
      tris_of(t, tr);
      std::array<int, 4> row;
      for (int f = 0; f < 4; ++f) {
        auto pos = std::lower_bound(interior.begin(), interior.end(), tr[f]);
        if (pos != interior.end() && *pos == tr[f]) row[f] = static_cast<int>(pos - interior.begin());
        else {
          auto it = lab.find(tr[f]);
          if (it == lab.end()) throw std::logic_error("born: boundary triangle without a label");
          row[f] = -(int)it->second - 1;
        }
      }
      rows.push_back(row);
    }
    int64_t N = 1;
    for (int i = 0; i < ki; ++i) N *= 7;
    wbuf.resize(N);
    double tot = 0;
    int digits[8] = {0};
    for (int64_t n = 0; n < N; ++n) {
      if (n) {  // increment the base-7 counter (digit 0 fastest)
        int i = 0;
        while (++digits[i] == 7) { digits[i] = 0; ++i; }
      }
      double w = 1.0;
      for (auto& row : rows) {
        int l[4];
        for (int f = 0; f < 4; ++f) l[f] = row[f] >= 0 ? digits[row[f]] : (-row[f] - 1);
        w *= W[idx(l[0], l[1], l[2], l[3])];
        if (w == 0.0) break;
      }
      wbuf[n] = w;
      tot += w;
    }
    if (!(tot > 0)) return false;
    if (zratio) {
      // Z_old: sum over fillings of the removed region's interior triangles with the same boundary labels
      std::vector<K3> ointerior;
      { std::unordered_set<K3, H3> seen;
        for (auto& t : net_gone) { K3 tr[4]; tris_of(t, tr); for (auto& x : tr) if (seen.insert(x).second && !tris_new.count(x)) ointerior.push_back(x); } }
      std::sort(ointerior.begin(), ointerior.end());
      const int ko = static_cast<int>(ointerior.size());
      if (ko > 7) throw std::logic_error("born: more than 7 old interior triangles");
      std::vector<std::array<int, 4>> orows;
      for (auto& t : net_gone) {
        K3 tr[4]; tris_of(t, tr); std::array<int, 4> row;
        for (int f = 0; f < 4; ++f) {
          auto pos = std::lower_bound(ointerior.begin(), ointerior.end(), tr[f]);
          if (pos != ointerior.end() && *pos == tr[f]) row[f] = static_cast<int>(pos - ointerior.begin());
          else {
            auto it = lab.find(tr[f]);
            if (it == lab.end()) throw std::logic_error("born: old boundary triangle without a label");
            row[f] = -(int)it->second - 1;
          }
        }
        orows.push_back(row);
      }
      int64_t NO = 1;
      for (int i = 0; i < ko; ++i) NO *= 7;
      double ztot = 0;
      int dg[8] = {0};
      for (int64_t n = 0; n < NO; ++n) {
        if (n) { int i = 0; while (++dg[i] == 7) { dg[i] = 0; ++i; } }
        double w = 1.0;
        for (auto& row : orows) {
          int l[4];
          for (int f = 0; f < 4; ++f) l[f] = row[f] >= 0 ? dg[row[f]] : (-row[f] - 1);
          w *= W[idx(l[0], l[1], l[2], l[3])];
          if (w == 0.0) break;
        }
        ztot += w;
      }
      if (ztot > 0) {
        const double dn = static_cast<double>(net_new.size()) - static_cast<double>(net_gone.size());
        const double lr = std::log(tot / ztot) - zratio_c * dn;
        if (lr < 0 && !(rng.random() < std::exp(lr))) { ++zrejects; ++st[3]; return false; }
      }
    }
    ++st[1];
    // sample one filling
    double u = rng.random() * tot, acc = 0;
    int64_t pick = N - 1;
    for (int64_t n = 0; n < N; ++n) {
      acc += wbuf[n];
      if (u < acc) { pick = n; break; }
    }
    // export: delete the labels of triangles that no longer exist
    for (auto& x : tris_gone)
      if (!tris_new.count(x)) lab.erase(x);
    for (int i = 0; i < ki; ++i) {
      lab[interior[i]] = static_cast<uint8_t>(pick % 7);
      pick /= 7;
    }
    commit_counts();
    ++st[2];
    return true;
  }

  void heatbath(Rng& rng) {
    std::unordered_map<K3, std::vector<K4>, H3> tmap;
    tmap.reserve(lab.size() * 2);
    for (auto& kv : tc) {
      K3 tr[4];
      tris_of(kv.first, tr);
      for (auto& x : tr) tmap[x].push_back(kv.first);
    }
    std::vector<K3> order;
    order.reserve(tmap.size());
    for (auto& kv : tmap) order.push_back(kv.first);
    std::sort(order.begin(), order.end());   // deterministic sweep order
    for (auto& tri : order) {
      const auto& tets = tmap[tri];
      uint8_t& L = lab.at(tri);
      const uint8_t old = L;
      double logw[7];
      for (int c = 0; c < 7; ++c) {
        L = static_cast<uint8_t>(c);
        double s = 0;
        for (auto& t : tets) {
          K3 tr[4];
          tris_of(t, tr);
          int l[4];
          for (int f = 0; f < 4; ++f) l[f] = lab.at(tr[f]);
          s += E[idx(l[0], l[1], l[2], l[3])];
        }
        logw[c] = -s;
      }
      double mx = *std::max_element(logw, logw + 7), w[7], tot = 0;
      for (int c = 0; c < 7; ++c) { w[c] = std::exp(logw[c] - mx); tot += w[c]; }
      if (tot < 1e-300) { L = old; continue; }
      double u = rng.random() * tot, acc = 0;
      int pick = 6;
      for (int c = 0; c < 7; ++c) { acc += w[c]; if (u < acc) { pick = c; break; } }
      L = static_cast<uint8_t>(pick);
    }
  }

  // A rejected (8,2) is undone by a (2,8) that recreates its vertex in the same slot with a fresh key
  // (as in the Python engine). Move the tet counts and labels of the vertex's spatial tets from the
  // old key to the new one. randomize: give the 6 triangles of the vertex fresh uniform labels, as the
  // Python implementation does (its FaceLabels.ensure sees new triangle keys); otherwise keep them.
  void rekey(const Triangulation& T, int32_t x, uint64_t kold, Rng& rng, bool randomize) {
    const uint64_t knew = T.vkey[x];
    if (knew == kold) return;
    std::vector<K4> tets;
    K4 k;
    for (int32_t p : T.vinc[x])
      if (spatial_tet(T, p, k)) {
        bool has = false;
        for (int i = 0; i < 4; ++i) has |= (k.v[i] == knew);
        if (has && std::find(tets.begin(), tets.end(), k) == tets.end()) tets.push_back(k);
      }
    std::sort(tets.begin(), tets.end());
    auto swapkey = [&](uint64_t v) { return v == knew ? kold : v; };
    std::vector<K3> newtris;
    for (auto& tn : tets) {
      K4 to;
      for (int i = 0; i < 4; ++i) to.v[i] = swapkey(tn.v[i]);
      std::sort(to.v, to.v + 4);
      auto it = tc.find(to);
      if (it == tc.end()) throw std::logic_error("born: rekey without an old tet");
      const int c = it->second;
      tc.erase(it);
      tc[tn] = c;
      K3 tr[4];
      tris_of(tn, tr);
      for (auto& x3 : tr)
        if ((x3.a == knew || x3.b == knew || x3.c == knew) &&
            std::find(newtris.begin(), newtris.end(), x3) == newtris.end()) newtris.push_back(x3);
    }
    std::sort(newtris.begin(), newtris.end());
    for (auto& tn : newtris) {
      const K3 to = make3(swapkey(tn.a), swapkey(tn.b), swapkey(tn.c));
      auto it = lab.find(to);
      if (it == lab.end()) throw std::logic_error("born: rekey without an old label");
      const uint8_t L = it->second;
      lab.erase(it);
      lab[tn] = randomize ? static_cast<uint8_t>(rng.integers(7)) : L;
    }
  }

  int64_t violating_tets() const {
    int64_t v = 0;
    for (auto& kv : tc) {
      K3 tr[4];
      tris_of(kv.first, tr);
      int l[4];
      for (int f = 0; f < 4; ++f) l[f] = lab.at(tr[f]);
      if (W[idx(l[0], l[1], l[2], l[3])] == 0.0) ++v;
    }
    return v;
  }

  // Consistency audit: incremental tet counts and label support against a recount.
  bool audit(const Triangulation& T, std::string& why) const {
    std::unordered_map<K4, int, H4> c2;
    K4 k;
    for (int32_t p : T.pent_bag.items)
      if (spatial_tet(T, p, k)) ++c2[k];
    if (c2.size() != tc.size()) { why = "tet set size"; return false; }
    for (auto& kv : c2) {
      auto it = tc.find(kv.first);
      if (it == tc.end() || it->second != kv.second) { why = "tet count"; return false; }
      if (kv.second != 2) { why = "spatial tet not in exactly two pentachora"; return false; }
    }
    std::unordered_set<K3, H3> live;
    for (auto& kv : c2) { K3 tr[4]; tris_of(kv.first, tr); for (auto& x : tr) live.insert(x); }
    if (live.size() != lab.size()) { why = "label support size"; return false; }
    for (auto& x : live)
      if (!lab.count(x)) { why = "live triangle without label"; return false; }
    return true;
  }
};

template <class T>
void opt(const json& j, const char* k, T& v) {
  if (j.contains(k) && !j[k].is_null()) v = j[k].get<T>();
}

std::string now_iso_b() {
  std::time_t t = std::time(nullptr);
  char buf[32];
  std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%SZ", std::gmtime(&t));
  return buf;
}

}  // namespace

int run_born(const std::string& config_path) {
  std::signal(SIGTERM, on_sig);
  std::signal(SIGINT, on_sig);
  const json cfg = json::parse(read_text(config_path));
  const json& cp = cfg.contains("couplings") ? cfg["couplings"] : cfg;
  double k0 = cp.at("k0"), Delta = cp.at("Delta"), k4 = cp.at("k4"), eps = cp.at("eps");
  int64_t target = cp.at("target_N41");
  std::string input = cfg.at("input"), output = cfg.at("output");
  uint64_t seed = 0;
  bool reseed = false, feedback = true, causal = true;
  int strictness = 2;
  int64_t sweeps = 0, to_sweep = -1, checkpoint_every = 200, audit_every = 200, links_every = 0,
          born_audit_every = 200, segment = 40;
  double gain = 0.5, wall_budget_s = 0;
  std::string profile_log, k4_log, stats_json, log_path, stop_file;
  bool emulate_python = false;   // reproduce the Python implementation's label redraw on rejected (8,2)
  bool gate = true;              // false: bare CDT control (no labels, no gate, no heat bath), same loop and logs
  bool resume_if_exists = false; // true: if the output checkpoint exists, continue from it (RNG, labels, k4, feedback)
  Born B;
  opt(cfg, "seed", seed); opt(cfg, "reseed", reseed); opt(cfg, "feedback", feedback);
  opt(cfg, "causal", causal); opt(cfg, "strictness", strictness); opt(cfg, "sweeps", sweeps);
  opt(cfg, "to_sweep", to_sweep); opt(cfg, "checkpoint_every", checkpoint_every);
  opt(cfg, "audit_every", audit_every); opt(cfg, "links_every", links_every);
  opt(cfg, "born_audit_every", born_audit_every); opt(cfg, "segment", segment); opt(cfg, "gain", gain);
  opt(cfg, "wall_budget_s", wall_budget_s); opt(cfg, "profile_log", profile_log); opt(cfg, "k4_log", k4_log);
  opt(cfg, "stats_json", stats_json); opt(cfg, "log", log_path); opt(cfg, "stop_file", stop_file);
  opt(cfg, "eta", B.eta); opt(cfg, "lam_strict", B.lam); opt(cfg, "emulate_python_82", emulate_python);
  opt(cfg, "gate", gate);
  opt(cfg, "zratio", B.zratio); opt(cfg, "zratio_c", B.zratio_c);
  if (B.zratio && (!gate || !cfg.contains("zratio_c"))) throw std::runtime_error("zratio needs gate=true and an explicit zratio_c");
  opt(cfg, "resume_if_exists", resume_if_exists);
  if (resume_if_exists && std::filesystem::exists(output)) { input = output; reseed = false; }
  if (!gate) { emulate_python = false; born_audit_every = 0; }
  B.tables();

  Triangulation T;
  json meta, extra;
  EngineState eng;
  load_checkpoint(input, T, meta, extra, eng);
  T.markers_on = false;   // S^3 record-measure runs carry no winding markers
  Rng rng(seed);
  if (eng.has_rng && !reseed) rng.set_state_hex(eng.rng_state);
  // labels from the checkpoint (Python FaceLabels payload or a previous cdt4 born run)
  if (extra.is_object() && extra.contains("lab"))
    for (auto& e : extra["lab"]) B.lab[make3(e[0].get<uint64_t>(), e[1].get<uint64_t>(), e[2].get<uint64_t>())] =
        static_cast<uint8_t>(e[3].get<int>());
  if (extra.is_object() && extra.contains("born_k4") && !reseed) k4 = extra["born_k4"].get<double>();
  const size_t loaded = B.lab.size();
  if (gate) B.rebuild(T, rng);
  T.on_remove = [&](int32_t p) {
    if (!B.collecting) return;
    K4 k;
    if (spatial_tet(T, p, k)) B.removed.push_back(k);
  };

  const int64_t start_sweep = eng.sweep;
  std::vector<int64_t> hist;
  if (!reseed && extra.is_object() && extra.contains("born_hist"))
    for (auto& v : extra["born_hist"]) hist.push_back(v.get<int64_t>());
  // On a resume, drop log rows written after the checkpoint so every sweep appears exactly once.
  auto truncate_after = [&](const std::string& path, bool csv) {
    if (path.empty() || start_sweep <= 0 || !std::filesystem::exists(path)) return;
    std::ifstream in(path, std::ios::binary);
    std::string line, kept;
    while (std::getline(in, line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      if (line.empty()) continue;
      int64_t sw = -1;
      if (csv) { if (line[0] >= '0' && line[0] <= '9') sw = std::stoll(line.substr(0, line.find(','))); else { kept += line + "\n"; continue; } }
      else { const size_t k = line.find("\"sw\": "); if (k != std::string::npos) sw = std::stoll(line.substr(k + 6)); }
      if (sw >= 0 && sw <= start_sweep) kept += line + "\n";
    }
    in.close();
    write_text_atomic(path, kept);
  };
  truncate_after(profile_log, false);
  truncate_after(k4_log, true);
  const int64_t target_sweep = to_sweep >= 0 ? to_sweep : start_sweep + sweeps;
  std::ofstream logf;
  if (!log_path.empty()) logf.open(log_path, std::ios::app | std::ios::binary);
  auto log = [&](const ojson& j) { if (logf) logf << j.dump() << "\n" << std::flush; std::cout << j.dump() << std::endl; };
  FILE* prof = profile_log.empty() ? nullptr : std::fopen(profile_log.c_str(), "ab");
  if (!profile_log.empty() && !prof) throw std::runtime_error("cannot open profile_log " + profile_log);
  FILE* k4f = nullptr;
  if (!k4_log.empty()) {
    const bool fresh = !std::filesystem::exists(k4_log);
    k4f = std::fopen(k4_log.c_str(), "ab");
    if (!k4f) throw std::runtime_error("cannot open k4_log " + k4_log);
    if (fresh) std::fprintf(k4f, "sweep,k4,segment_mean_residual\n");
  }
  log({{"event", "start"}, {"time", now_iso_b()}, {"input", input}, {"start_sweep", start_sweep},
       {"target_sweep", target_sweep}, {"k0", k0}, {"Delta", Delta}, {"k4", k4}, {"eps", eps},
       {"target_N41", target}, {"eta", B.eta}, {"lam_strict", B.lam}, {"labels_loaded", loaded},
       {"labels_after_rebuild", B.lab.size()}, {"N4", T.N4()}, {"N41", T.n41}, {"N32", T.n32}, {"N0", T.N0()},
       {"violating_tets", gate ? B.violating_tets() : 0}, {"gate", gate}, {"rng", eng.has_rng && !reseed ? "restored" : "seeded"}});
  if (B.zratio) log({{"event", "zratio"}, {"zratio", true}, {"zratio_c", B.zratio_c}});

  auto save = [&](const std::string& path) {
    json ex = json::object();
    ex["kind"] = "closure";
    json arr = json::array();
    std::vector<std::pair<K3, uint8_t>> v(B.lab.begin(), B.lab.end());
    std::sort(v.begin(), v.end(), [](auto& a, auto& b) { return a.first < b.first; });
    for (auto& kv : v) arr.push_back({kv.first.a, kv.first.b, kv.first.c, (int)kv.second});
    ex["lab"] = arr;
    ex["born_k4"] = k4;
    {
      json h = json::array();
      const size_t n0 = hist.size() > (size_t)segment ? hist.size() - (size_t)segment : 0;
      for (size_t i = n0; i < hist.size(); ++i) h.push_back(hist[i]);
      ex["born_hist"] = h;
    }
    EngineState e;
    e.sweep = eng.sweep;
    e.has_rng = true;
    e.rng_state = rng.state_hex();
    json m = meta;
    m["sweep"] = eng.sweep;
    m["engine"] = "cdt4-born";
    m["couplings"] = {{"k0", k0}, {"Delta", Delta}, {"k4", k4}, {"eps", eps}, {"target_N41", target}};
    save_checkpoint(path, T, m, ex, e);
  };
  auto action = [&]() {
    const int64_t dd = T.n41 - target;
    return -(k0 + 6 * Delta) * (double)T.N0() + k4 * (double)(T.n41 + T.n32) + Delta * (double)T.n41 +
           eps * (double)(dd * dd);
  };
  auto action_delta = [&](int64_t dN0, int64_t dN41, int64_t dN32) {
    const int64_t n41 = T.n41 + dN41, n32 = T.n32 + dN32, dd = n41 - target;
    const double Snew = -(k0 + 6 * Delta) * (double)(T.N0() + dN0) + k4 * (double)(n41 + n32) +
                        Delta * (double)n41 + eps * (double)(dd * dd);
    return Snew - action();
  };
  auto write_stats = [&]() {
    if (stats_json.empty()) return;
    ojson s = ojson::object();
    for (auto& kv : B.stats)
      if (B.zratio) s[std::to_string(kv.first.first) + "->" + std::to_string(kv.first.second)] = {kv.second[0], kv.second[1], kv.second[2], kv.second[3]};
      else s[std::to_string(kv.first.first) + "->" + std::to_string(kv.first.second)] = {kv.second[0], kv.second[1], kv.second[2]};
    ojson o = {{"sweep", eng.sweep}, {"k4", k4}, {"gate", gate}, {"violating_tets", gate ? B.violating_tets() : 0}, {"n_tets", (int64_t)B.tc.size()}, {"moves", s}};
    write_text_atomic(stats_json, o.dump(1));
  };

  std::vector<int32_t> news;
  int64_t gated = 0, rekeys = 0;
  auto t0 = std::chrono::steady_clock::now();
  std::string status = "complete";
  while (eng.sweep < target_sweep) {
    const int64_t attempts = std::max<int64_t>(1, T.N4());
    for (int64_t a = 0; a < attempts; ++a) {
      Triangulation::Site st;
      T.choose_site(rng, st);
      Triangulation::CountDelta d;
      Undo undo;
      T.dry_ = &d;
      const bool valid = T.apply_site(st, news, undo);
      T.dry_ = nullptr;
      if (!valid) continue;
      const double dS = action_delta(d.dN0, d.dN41, d.dN32);
      const double H = hastings_log(st.mt, T.N4(), T.N0());
      const bool is82 = (st.mt == Move::M82);
      const int32_t x82 = is82 ? st.v[0] : -1;
      const uint64_t kold82 = is82 ? T.vkey[x82] : 0;
      if (!(rng.random() < std::exp(std::min(50.0, -dS + H)))) {
        if (gate && is82 && emulate_python) {   // Python: apply, then undo -> fresh vertex id, fresh labels
          T.refresh_vertex(x82);
          B.rekey(T, x82, kold82, rng, true);
          ++rekeys;
        }
        continue;
      }
      B.removed.clear();
      B.collecting = gate;
      const bool applied = T.apply_site(st, news, undo);
      B.collecting = false;
      if (!applied) throw std::logic_error("move failed after a successful dry run");
      bool undone = false;
      if (!T.passes_filters(news, strictness, causal)) {
        if (!T.apply_undo(undo)) throw std::logic_error("undo failed after a filter rejection");
        undone = true;
      } else if (gate && !B.gate_commit(T, news, rng)) {
        if (!T.apply_undo(undo)) throw std::logic_error("undo failed after a gate rejection");
        ++gated;
        undone = true;
      }
      if (gate && undone && is82) {
        if (!T.valloc[x82] || T.vkey[x82] != T.next_vid - 1) throw std::logic_error("born: (8,2) undo did not reuse the slot");
        B.rekey(T, x82, kold82, rng, emulate_python);
        ++rekeys;
      }
    }
    if (gate) B.heatbath(rng);
    ++eng.sweep;
    hist.push_back(T.n41 - target);
    if (feedback && segment > 0 && eng.sweep % segment == 0) {
      const int64_t h = std::max<int64_t>(1, segment / 2);
      double r = 0;
      const int64_t n = std::min<int64_t>(h, (int64_t)hist.size());
      for (int64_t i = 0; i < n; ++i) r += (double)hist[hist.size() - 1 - i];
      r /= (double)n;
      k4 += gain * 2 * eps * r;
      if (k4f) { std::fprintf(k4f, "%lld,%.6f,%.2f\n", (long long)eng.sweep, k4, r); std::fflush(k4f); }
    }
    if (prof) {
      std::vector<int64_t> pr = volume_profile(T);
      std::string s = "{\"sw\": " + std::to_string(eng.sweep) + ", \"n41\": " + std::to_string(T.n41) +
                      ", \"n32\": " + std::to_string(T.n32) + ", \"n0\": " + std::to_string(T.N0()) +
                      ", \"maxdeg\": " + std::to_string(T.max_vertex_order()) + ", \"prof\": [";
      for (size_t i = 0; i < pr.size(); ++i) s += (i ? ", " : "") + std::to_string(pr[i]);
      s += "]}\n";
      std::fputs(s.c_str(), prof);
      std::fflush(prof);
    }
    if (eng.sweep % 50 == 0) write_stats();
    const bool last = eng.sweep >= target_sweep;
    const bool stop_req = g_stop_b || (!stop_file.empty() && std::filesystem::exists(stop_file)) ||
                          (wall_budget_s > 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > wall_budget_s);
    if ((audit_every > 0 && eng.sweep % audit_every == 0) || last || stop_req) {
      const bool links = (links_every > 0 && eng.sweep % links_every == 0) || last;
      VerifyReport vr = verify(T, links);
      FoliationReport fr = causal_slice_report(T);
      std::string why;
      const bool bok = (born_audit_every > 0) ? B.audit(T, why) : true;
      const bool good = vr.ok && fr.bad_triangles == 0 && fr.same_side == 0 && bok;
      log({{"event", "audit"}, {"sweep", eng.sweep}, {"ok", good}, {"verify_ok", vr.ok}, {"links_checked", vr.links_checked},
           {"link_failures", vr.link_failures}, {"foliation_bad_triangles", fr.bad_triangles},
           {"same_side_tetrahedra", fr.same_side}, {"born_ok", bok}, {"born_why", why},
           {"violating_tets", gate ? B.violating_tets() : 0}, {"N4", T.N4()}, {"N41", T.n41}, {"N32", T.n32}, {"N0", T.N0()},
           {"k4", k4}, {"gated_rejections", gated}, {"rekeys_82", rekeys},
           {"seconds_per_sweep", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() /
                                     std::max<int64_t>(1, eng.sweep - start_sweep)}});
      if (!good) { status = "audit_failed"; save(output + ".audit_failed.json"); break; }
    }
    if (last || stop_req || (checkpoint_every > 0 && eng.sweep % checkpoint_every == 0)) save(output);
    if (stop_req && !last) { status = "paused"; break; }
  }
  write_stats();
  if (B.zratio) log({{"event", "zratio_end"}, {"sweep", eng.sweep}, {"z_rejections", B.zrejects}});
  if (prof) std::fclose(prof);
  if (k4f) std::fclose(k4f);
  log({{"event", "end"}, {"time", now_iso_b()}, {"status", status}, {"sweep", eng.sweep}, {"final_k4", k4},
       {"seconds", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()},
       {"N4", T.N4()}, {"N41", T.n41}, {"N32", T.n32}, {"N0", T.N0()}, {"gated_rejections", gated}});
  return status == "complete" || status == "paused" ? 0 : 2;
}

}  // namespace cdt
