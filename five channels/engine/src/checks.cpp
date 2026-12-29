#include "checks.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_map>

namespace cdt {

namespace {

constexpr int kBits = 21;
constexpr uint64_t kMask = (1ULL << kBits) - 1;

void require_small_slots(const Triangulation& T) {
  if (T.vtime.size() >= (1ULL << kBits)) throw std::runtime_error("vertex slots exceed 2^21");
}

}  // namespace

GluingAudit gluing_audit(const Triangulation& T) {
  GluingAudit g;
  const auto& items = T.pent_bag.items;
  g.N4 = static_cast<int64_t>(items.size());
  for (int32_t p : items) {
    int32_t seen[5];
    int cnt[5];
    int ns = 0;
    for (int i = 0; i < 5; ++i) {
      const int32_t q = T.pn[p][i];
      if (q == -1 || !T.alive(q)) {
        ++g.bad_neighbor_pointers;
        continue;
      }
      ++g.glued_slots;
      if (q == p) ++g.tadpoles;
      bool back = false;
      for (int j = 0; j < 5; ++j)
        if (T.pn[q][j] == p) back = true;
      if (!back) ++g.bad_neighbor_pointers;
      int k = 0;
      for (; k < ns; ++k)
        if (seen[k] == q) break;
      if (k == ns) {
        seen[ns] = q;
        cnt[ns] = 1;
        ++ns;
      } else {
        ++cnt[k];
      }
    }
    for (int k = 0; k < ns; ++k)
      if (cnt[k] > 1) g.self_energy_pairs += cnt[k] - 1;
  }
  // dual-graph connectivity
  g.connected = true;
  if (!items.empty()) {
    std::vector<uint8_t> mark(T.pv.size(), 0);
    std::vector<int32_t> stack = {items[0]};
    mark[items[0]] = 1;
    size_t seen = 1;
    while (!stack.empty()) {
      const int32_t u = stack.back();
      stack.pop_back();
      for (int i = 0; i < 5; ++i) {
        const int32_t w = T.pn[u][i];
        if (T.alive(w) && !mark[w]) {
          mark[w] = 1;
          ++seen;
          stack.push_back(w);
        }
      }
    }
    g.connected = (seen == items.size());
  }
  // face/vertex consistency, duplicates, degeneracy
  for (int32_t p : items) {
    const P5& vs = T.pv[p];
    for (int i = 0; i < 5; ++i) {
      const int32_t q = T.pn[p][i];
      if (q == -1 || !T.alive(q)) continue;
      int j = -1;
      for (int k = 0; k < 5; ++k)
        if (T.pn[q][k] == p) { j = k; break; }
      if (j < 0) continue;
      int32_t fp[4], fq[4];
      int a = 0, b = 0;
      for (int k = 0; k < 5; ++k) {
        if (k != i) fp[a++] = vs[k];
        if (k != j) fq[b++] = T.pv[q][k];
      }
      std::sort(fp, fp + 4);
      std::sort(fq, fq + 4);
      const int na = static_cast<int>(std::unique(fp, fp + 4) - fp);
      const int nb = static_cast<int>(std::unique(fq, fq + 4) - fq);
      if (na != nb || !std::equal(fp, fp + na, fq)) ++g.face_vertex_mismatch;
    }
  }
  {
    std::vector<std::array<int32_t, 5>> sets;
    sets.reserve(items.size());
    for (int32_t p : items) {
      std::array<int32_t, 5> s = T.pv[p];
      std::sort(s.begin(), s.end());
      const int n = static_cast<int>(std::unique(s.begin(), s.end()) - s.begin());
      if (n != 5) {
        ++g.degenerate_pentachora;
        for (int k = n; k < 5; ++k) s[k] = -1;  // frozenset identity for degenerate sets
      }
      sets.push_back(s);
    }
    std::sort(sets.begin(), sets.end());
    for (size_t i = 1; i < sets.size(); ++i)
      if (sets[i] == sets[i - 1]) ++g.dup_pentachora;
  }
  g.all_faces_glued = (g.glued_slots == 5 * g.N4);
  g.is_simplicial = (g.face_vertex_mismatch == 0 && g.dup_pentachora == 0 && g.degenerate_pentachora == 0);
  return g;
}

namespace {

// Link of one vertex: necessary S^3 conditions of v5_cdt_link.check_link_is_s3_necessary_conditions.
bool link_ok(const Triangulation& T, int32_t v) {
  std::vector<std::array<int32_t, 4>> tets;
  for (int32_t p : T.vinc[v]) {
    std::array<int32_t, 4> t;
    int m = 0;
    bool has_v = false;
    for (int i = 0; i < 5; ++i) {
      if (T.pv[p][i] == v && !has_v) { has_v = true; continue; }
      if (m < 4) t[m++] = T.pv[p][i];
    }
    if (m != 4) continue;
    std::sort(t.begin(), t.end());
    tets.push_back(t);
  }
  std::sort(tets.begin(), tets.end());
  tets.erase(std::unique(tets.begin(), tets.end()), tets.end());
  if (tets.empty()) return false;
  // local vertex indices
  std::vector<int32_t> verts;
  for (auto& t : tets) verts.insert(verts.end(), t.begin(), t.end());
  std::sort(verts.begin(), verts.end());
  verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
  auto loc = [&](int32_t x) {
    return static_cast<uint32_t>(std::lower_bound(verts.begin(), verts.end(), x) - verts.begin());
  };
  const size_t nt = tets.size();
  std::vector<std::array<uint32_t, 4>> lt(nt);
  for (size_t i = 0; i < nt; ++i)
    for (int k = 0; k < 4; ++k) lt[i][k] = loc(tets[i][k]);
  // triangles with their tetrahedra
  struct TriRef { uint64_t key; uint32_t tet; };
  std::vector<TriRef> tri_refs;
  tri_refs.reserve(4 * nt);
  auto key3 = [](uint32_t a, uint32_t b, uint32_t c) {
    return (uint64_t(a) << 42) | (uint64_t(b) << 21) | uint64_t(c);
  };
  for (size_t i = 0; i < nt; ++i) {
    const auto& t = lt[i];
    tri_refs.push_back({key3(t[0], t[1], t[2]), (uint32_t)i});
    tri_refs.push_back({key3(t[0], t[1], t[3]), (uint32_t)i});
    tri_refs.push_back({key3(t[0], t[2], t[3]), (uint32_t)i});
    tri_refs.push_back({key3(t[1], t[2], t[3]), (uint32_t)i});
  }
  std::sort(tri_refs.begin(), tri_refs.end(),
            [](const TriRef& a, const TriRef& b) { return a.key < b.key || (a.key == b.key && a.tet < b.tet); });
  // unique triangles and the 3-manifold condition: each triangle in exactly 2 tetrahedra
  std::vector<uint64_t> tris;
  // union-find on tetrahedra for connectivity
  std::vector<uint32_t> parent(nt);
  for (size_t i = 0; i < nt; ++i) parent[i] = (uint32_t)i;
  auto findp = [&](uint32_t x) {
    while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
    return x;
  };
  bool tri_ok = true;
  for (size_t i = 0; i < tri_refs.size();) {
    size_t j = i;
    while (j < tri_refs.size() && tri_refs[j].key == tri_refs[i].key) ++j;
    tris.push_back(tri_refs[i].key);
    if (j - i != 2) tri_ok = false;
    for (size_t k = i + 1; k < j; ++k) {
      const uint32_t a = findp(tri_refs[i].tet), b = findp(tri_refs[k].tet);
      if (a != b) parent[a] = b;
    }
    i = j;
  }
  // edges
  std::vector<uint64_t> edges;
  edges.reserve(6 * nt);
  for (auto& t : lt)
    for (int a = 0; a < 4; ++a)
      for (int b = a + 1; b < 4; ++b) edges.push_back((uint64_t(t[a]) << 21) | t[b]);
  std::sort(edges.begin(), edges.end());
  edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
  const int64_t chi = (int64_t)verts.size() - (int64_t)edges.size() + (int64_t)tris.size() - (int64_t)nt;
  if (chi != 0) return false;
  const uint32_t root = findp(0);
  for (size_t i = 1; i < nt; ++i)
    if (findp((uint32_t)i) != root) return false;
  if (!tri_ok) return false;
  // edge links: third vertices from triangles; adjacency from tetrahedra; must be one circle
  struct Third { uint64_t edge; uint32_t x; };
  std::vector<Third> thirds;
  thirds.reserve(3 * tris.size());
  for (uint64_t k : tris) {
    const uint32_t a = (k >> 42) & kMask, b = (k >> 21) & kMask, c = k & kMask;
    thirds.push_back({(uint64_t(a) << 21) | b, c});
    thirds.push_back({(uint64_t(a) << 21) | c, b});
    thirds.push_back({(uint64_t(b) << 21) | c, a});
  }
  struct Pair { uint64_t edge; uint32_t x, y; };
  std::vector<Pair> pairs;
  pairs.reserve(6 * nt);
  for (auto& t : lt)
    for (int a = 0; a < 4; ++a)
      for (int b = a + 1; b < 4; ++b) {
        uint32_t r[2];
        int m = 0;
        for (int c = 0; c < 4; ++c)
          if (c != a && c != b) r[m++] = t[c];
        pairs.push_back({(uint64_t(t[a]) << 21) | t[b], r[0], r[1]});
      }
  std::sort(thirds.begin(), thirds.end(), [](const Third& a, const Third& b) {
    return a.edge < b.edge || (a.edge == b.edge && a.x < b.x);
  });
  std::sort(pairs.begin(), pairs.end(), [](const Pair& a, const Pair& b) { return a.edge < b.edge; });
  size_t pi = 0;
  std::vector<uint32_t> xs;
  std::vector<std::vector<uint32_t>> adj;
  for (size_t i = 0; i < thirds.size();) {
    size_t j = i;
    while (j < thirds.size() && thirds[j].edge == thirds[i].edge) ++j;
    const uint64_t e = thirds[i].edge;
    if (j - i < 3) return false;
    xs.clear();
    for (size_t k = i; k < j; ++k) xs.push_back(thirds[k].x);
    adj.assign(xs.size(), {});
    auto ix = [&](uint32_t x) { return std::lower_bound(xs.begin(), xs.end(), x) - xs.begin(); };
    while (pi < pairs.size() && pairs[pi].edge < e) ++pi;
    size_t pj = pi;
    while (pj < pairs.size() && pairs[pj].edge == e) {
      const auto ia = ix(pairs[pj].x), ib = ix(pairs[pj].y);
      adj[ia].push_back((uint32_t)ib);
      adj[ib].push_back((uint32_t)ia);
      ++pj;
    }
    for (auto& a : adj) {
      std::sort(a.begin(), a.end());
      a.erase(std::unique(a.begin(), a.end()), a.end());
      if (a.size() != 2) return false;
    }
    // single cycle
    std::vector<uint8_t> seen(xs.size(), 0);
    std::vector<uint32_t> st = {0};
    seen[0] = 1;
    size_t cnt = 1;
    while (!st.empty()) {
      const uint32_t u = st.back();
      st.pop_back();
      for (uint32_t w : adj[u])
        if (!seen[w]) { seen[w] = 1; ++cnt; st.push_back(w); }
    }
    if (cnt != xs.size()) return false;
    i = j;
  }
  return true;
}

}  // namespace

int64_t count_link_failures(const Triangulation& T) {
  int64_t bad = 0;
  for (size_t v = 0; v < T.valloc.size(); ++v)
    if (T.valloc[v] && !link_ok(T, static_cast<int32_t>(v))) ++bad;
  return bad;
}

VerifyReport verify(const Triangulation& T, bool check_links) {
  require_small_slots(T);
  VerifyReport r;
  r.gluing = gluing_audit(T);
  const auto& g = r.gluing;
  r.ok_gluing_only = (g.bad_neighbor_pointers == 0 && g.all_faces_glued && g.tadpoles == 0 &&
                      g.self_energy_pairs == 0 && g.connected);
  T.recount_types(r.types[0], r.types[1], r.types[2]);
  r.running_counts_match = (r.types[0] == T.n41 && r.types[1] == T.n32 && r.types[2] == T.nother);
  // f-vector from vertex tuples (Python f_vector; N4 is the pentachoron count)
  {
    std::vector<uint64_t> e, t;
    std::vector<unsigned __int128> te;
    std::vector<uint8_t> vseen(T.vtime.size(), 0);
    int64_t nv = 0;
    for (int32_t p : T.pent_bag.items) {
      int32_t s[5];
      for (int i = 0; i < 5; ++i) s[i] = T.pv[p][i];
      std::sort(s, s + 5);
      for (int i = 0; i < 5; ++i)
        if (!vseen[s[i]]) { vseen[s[i]] = 1; ++nv; }
      for (int a = 0; a < 5; ++a)
        for (int b = a + 1; b < 5; ++b) {
          e.push_back((uint64_t(s[a]) << 21) | uint64_t(s[b]));
          for (int c = b + 1; c < 5; ++c) {
            t.push_back((uint64_t(s[a]) << 42) | (uint64_t(s[b]) << 21) | uint64_t(s[c]));
            for (int d = c + 1; d < 5; ++d)
              te.push_back(((unsigned __int128)s[a] << 63) | ((unsigned __int128)s[b] << 42) |
                           ((unsigned __int128)s[c] << 21) | (unsigned __int128)s[d]);
          }
        }
    }
    std::sort(e.begin(), e.end());
    std::sort(t.begin(), t.end());
    std::sort(te.begin(), te.end());
    r.f_vector[0] = nv;
    r.f_vector[1] = std::unique(e.begin(), e.end()) - e.begin();
    r.f_vector[2] = std::unique(t.begin(), t.end()) - t.begin();
    r.f_vector[3] = std::unique(te.begin(), te.end()) - te.begin();
    r.f_vector[4] = T.N4();
    r.euler_char = r.f_vector[0] - r.f_vector[1] + r.f_vector[2] - r.f_vector[3] + r.f_vector[4];
  }
  r.links_checked = check_links && g.is_simplicial;
  r.link_failures = r.links_checked ? count_link_failures(T) : -1;
  r.ok = r.ok_gluing_only && r.types[2] == 0 && r.running_counts_match;
  if (g.is_simplicial) r.ok = r.ok && r.euler_char == 0 && (!r.links_checked || r.link_failures == 0);
  return r;
}

FoliationReport causal_slice_report(const Triangulation& T) {
  require_small_slots(T);
  FoliationReport rep;
  struct Ent { unsigned __int128 tet; int apex_t; int t4; };
  std::vector<Ent> ents;
  ents.reserve(T.pent_bag.size());
  for (int32_t p : T.pent_bag.items) {
    const P5& vs = T.pv[p];
    int t0 = T.vtime[vs[0]], t1 = -1, c0 = 0, c1 = 0;
    bool bad = false;
    for (int i = 0; i < 5; ++i) {
      const int t = T.vtime[vs[i]];
      if (t == t0) ++c0;
      else if (t1 == -1 || t == t1) { t1 = t; ++c1; }
      else bad = true;
    }
    if (bad || t1 == -1) continue;
    if (!((c0 == 4 && c1 == 1) || (c0 == 1 && c1 == 4))) continue;
    const int t4 = (c0 == 4) ? t0 : t1;
    int32_t s[4];
    int m = 0, apex_t = -1;
    for (int i = 0; i < 5; ++i) {
      if (T.vtime[vs[i]] == t4) s[m++] = vs[i];
      else apex_t = T.vtime[vs[i]];
    }
    std::sort(s, s + 4);
    const unsigned __int128 key = ((unsigned __int128)s[0] << 63) | ((unsigned __int128)s[1] << 42) |
                                  ((unsigned __int128)s[2] << 21) | (unsigned __int128)s[3];
    ents.push_back({key, apex_t, t4});
  }
  std::sort(ents.begin(), ents.end(), [](const Ent& a, const Ent& b) { return a.tet < b.tet; });
  std::vector<uint64_t> tris;
  for (size_t i = 0; i < ents.size();) {
    size_t j = i;
    while (j < ents.size() && ents[j].tet == ents[i].tet) ++j;
    const int t4 = ents[i].t4;
    const int up = ((t4 + 1) % T.K + T.K) % T.K, dn = ((t4 - 1) % T.K + T.K) % T.K;
    bool good = (j - i == 2);
    if (good) {
      const int a = ents[i].apex_t, b = ents[i + 1].apex_t;
      // {a, b} == {up, dn} as sets
      const bool has_up = (a == up || b == up), has_dn = (a == dn || b == dn);
      good = has_up && has_dn && (a == up || a == dn) && (b == up || b == dn);
    }
    if (!good) ++rep.same_side;
    const unsigned __int128 k = ents[i].tet;
    const uint64_t s0 = (uint64_t)(k >> 63) & kMask, s1 = (uint64_t)(k >> 42) & kMask,
                   s2 = (uint64_t)(k >> 21) & kMask, s3 = (uint64_t)k & kMask;
    tris.push_back((s0 << 42) | (s1 << 21) | s2);
    tris.push_back((s0 << 42) | (s1 << 21) | s3);
    tris.push_back((s0 << 42) | (s2 << 21) | s3);
    tris.push_back((s1 << 42) | (s2 << 21) | s3);
    i = j;
  }
  std::sort(tris.begin(), tris.end());
  for (size_t i = 0; i < tris.size();) {
    size_t j = i;
    while (j < tris.size() && tris[j] == tris[i]) ++j;
    rep.incidence_hist[(int64_t)(j - i)] += 1;
    i = j;
  }
  for (auto& kv : rep.incidence_hist)
    if (kv.first != 2) rep.bad_triangles += kv.second;
  return rep;
}

std::vector<int64_t> volume_profile(const Triangulation& T) {
  std::vector<int64_t> prof(T.K, 0);
  for (int32_t p : T.pent_bag.items) {
    const P5& vs = T.pv[p];
    int t0 = T.vtime[vs[0]], t1 = -1, c0 = 0, c1 = 0;
    bool bad = false;
    for (int i = 0; i < 5; ++i) {
      const int t = T.vtime[vs[i]];
      if (t == t0) ++c0;
      else if (t1 == -1 || t == t1) { t1 = t; ++c1; }
      else bad = true;
    }
    if (bad || t1 == -1) continue;
    if (c0 == 4 && c1 == 1) prof[t0] += 1;
    else if (c0 == 1 && c1 == 4) prof[t1] += 1;
  }
  return prof;
}

double hausdorff_dim(const Triangulation& T, uint64_t seed, int n_centers, int maxr) {
  const auto& items = T.pent_bag.items;
  const size_t nt = items.size();
  if (nt < 50) return std::nan("");
  std::vector<int32_t> local(T.pv.size(), -1);
  for (size_t i = 0; i < nt; ++i) local[items[i]] = static_cast<int32_t>(i);
  Rng rng(seed);
  std::vector<double> shells(maxr + 1, 0.0);
  const size_t nc = std::min<size_t>(n_centers, nt);
  std::vector<int32_t> centers;
  {
    // distinct centers
    std::vector<uint8_t> used(nt, 0);
    while (centers.size() < nc) {
      const size_t c = rng.integers(nt);
      if (!used[c]) { used[c] = 1; centers.push_back(static_cast<int32_t>(c)); }
    }
  }
  std::vector<uint32_t> stamp(nt, 0);
  uint32_t mark = 0;
  std::vector<int32_t> frontier, nxt;
  for (int32_t c : centers) {
    ++mark;
    stamp[c] = mark;
    frontier.assign(1, c);
    for (int r = 1; r <= maxr; ++r) {
      nxt.clear();
      for (int32_t u : frontier)
        for (int i = 0; i < 5; ++i) {
          const int32_t q = T.pn[items[u]][i];
          if (!T.alive(q)) continue;
          const int32_t w = local[q];
          if (stamp[w] != mark) { stamp[w] = mark; nxt.push_back(w); }
        }
      if (nxt.empty()) break;
      shells[r] += static_cast<double>(nxt.size());
      frontier.swap(nxt);
    }
  }
  for (auto& s : shells) s /= static_cast<double>(centers.size());
  std::vector<double> V(maxr + 1, 0.0);
  double acc = 0.0;
  for (int r = 0; r <= maxr; ++r) { acc += shells[r]; V[r] = acc; }
  int peak = 3;
  {
    double best = -1.0;
    bool any = false;
    for (int r = 1; r <= maxr; ++r) {
      if (shells[r] != 0.0) any = true;
      if (shells[r] > best) { best = shells[r]; peak = r; }
    }
    if (!any) peak = 3;
  }
  const int lo = 2, hi = std::max(4, peak);
  double sx = 0, sy = 0, sxx = 0, sxy = 0;
  int n = 0;
  for (int r = lo; r <= std::min(hi, maxr); ++r) {
    if (V[r] <= 0) continue;
    const double x = std::log((double)r), y = std::log(V[r]);
    sx += x; sy += y; sxx += x * x; sxy += x * y; ++n;
  }
  if (n < 3) return std::nan("");
  return (n * sxy - sx * sy) / (n * sxx - sx * sx);
}

}  // namespace cdt
