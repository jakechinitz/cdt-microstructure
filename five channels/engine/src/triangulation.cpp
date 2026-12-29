// cdt4 -- core structure, moves, proposal, filters and markers.
// Each function names the Python function it ports; comments note any deliberate difference.
#include "triangulation.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace cdt {

namespace {

inline bool in(const int32_t* a, int n, int32_t x) {
  for (int i = 0; i < n; ++i)
    if (a[i] == x) return true;
  return false;
}

// Python float % 1.0 (CPython float_rem semantics).
inline double pymod1(double x) {
  double m = std::fmod(x, 1.0);
  if (m != 0.0) {
    if (m < 0) m += 1.0;
  } else {
    m = std::copysign(0.0, 1.0);
  }
  return m;
}

}  // namespace

// ---------------------------------------------------------------------------------------------
// construction
// ---------------------------------------------------------------------------------------------

int32_t Triangulation::new_vertex(int time) { return new_vertex_with_key(time, next_vid++); }

int32_t Triangulation::new_vertex_with_key(int time, uint64_t key) {
  int32_t v;
  if (!vfree.empty()) {
    v = vfree.back();
    vfree.pop_back();
  } else {
    v = static_cast<int32_t>(vtime.size());
    vtime.push_back(0);
    vkey.push_back(0);
    vinc.emplace_back();
    vbagpos.push_back(-1);
    valloc.push_back(0);
    theta.push_back({0.0, 0.0, 0.0});
    has_theta.push_back(0);
    uncertain.push_back(0);
  }
  vtime[v] = time;
  vkey[v] = key;
  vinc[v].clear();
  vbagpos[v] = -1;
  valloc[v] = 1;
  has_theta[v] = 0;
  uncertain[v] = 0;
  return v;
}

void Triangulation::free_vertex(int32_t v) {
  if (!valloc[v]) return;
  if (!vinc[v].empty()) throw std::logic_error("free_vertex on a vertex still in use");
  vert_bag.discard(v);
  valloc[v] = 0;
  has_theta[v] = 0;
  uncertain[v] = 0;
  vfree.push_back(v);
}

int32_t Triangulation::alloc_pent_slot() {
  if (!pfree.empty()) {
    const int32_t p = pfree.back();
    pfree.pop_back();
    return p;
  }
  const int32_t p = static_cast<int32_t>(pv.size());
  pv.push_back({-1, -1, -1, -1, -1});
  pn.push_back({-1, -1, -1, -1, -1});
  pkey.push_back(0);
  pbagpos.push_back(-1);
  return p;
}

void Triangulation::sort_by_key(int32_t* vs, int n) const {
  std::sort(vs, vs + n, [this](int32_t a, int32_t b) { return vkey[a] < vkey[b]; });
}

int32_t Triangulation::add_pentachoron(const int32_t* vs) {
  return add_pentachoron_with_key(vs, next_pid++);
}

int32_t Triangulation::add_pentachoron_with_key(const int32_t* vs_in, uint64_t key) {
  int32_t vs[5] = {vs_in[0], vs_in[1], vs_in[2], vs_in[3], vs_in[4]};
  sort_by_key(vs, 5);
  const int32_t p = alloc_pent_slot();
  for (int i = 0; i < 5; ++i) {
    pv[p][i] = vs[i];
    pn[p][i] = -1;
  }
  pkey[p] = key;
  for (int i = 0; i < 5; ++i) {
    const int32_t v = vs[i];
    if (vinc[v].empty()) vert_bag.add(v);
    vinc[v].push_back(p);
  }
  pent_bag.add(p);
  switch (classify(vs)) {
    case 0: ++n41; break;
    case 1: ++n32; break;
    default: ++nother;
  }
  return p;
}

void Triangulation::remove_pentachoron(int32_t p) {
  if (on_remove) on_remove(p);
  switch (classify(pv[p].data())) {
    case 0: --n41; break;
    case 1: --n32; break;
    default: --nother;
  }
  pent_bag.discard(p);
  for (int i = 0; i < 5; ++i) {
    const int32_t v = pv[p][i];
    auto& L = vinc[v];
    for (size_t j = 0; j < L.size(); ++j) {
      if (L[j] == p) {
        L[j] = L.back();
        L.pop_back();
        break;
      }
    }
    if (L.empty()) vert_bag.discard(v);
  }
  pfree.push_back(p);
}

// ---------------------------------------------------------------------------------------------
// queries
// ---------------------------------------------------------------------------------------------

int Triangulation::classify(const int32_t* vs) const {
  int t0 = vtime[vs[0]], t1 = t0, n_t1 = 0;
  bool two = false;
  for (int i = 1; i < 5; ++i) {
    const int t = vtime[vs[i]];
    if (t == t0) continue;
    if (!two) {
      two = true;
      t1 = t;
    } else if (t != t1) {
      return 2;  // more than two times
    }
  }
  if (!two) return 2;
  const int lo = std::min(t0, t1);
  int a = 0;
  for (int i = 0; i < 5; ++i)
    if (vtime[vs[i]] == lo) ++a;
  (void)n_t1;
  if (a == 4 || a == 1) return 0;
  if (a == 3 || a == 2) return 1;
  return 2;
}

bool Triangulation::cdt_ok(const int32_t* vs) const { return classify(vs) != 2; }

int Triangulation::drop_index(int32_t p, const int32_t* face) const {
  for (int i = 0; i < 5; ++i)
    if (!in(face, 4, pv[p][i])) return i;
  return -1;
}

int32_t Triangulation::get_nbr_across(int32_t p, const int32_t* face) const {
  int i = drop_index(p, face);
  if (i < 0) i = 4;  // Python list index -1
  return pn[p][i];
}

void Triangulation::set_nbr_across(int32_t p, const int32_t* face, int32_t q) {
  int i = drop_index(p, face);
  if (i < 0) i = 4;
  pn[p][i] = q;
}

bool Triangulation::back_rewire(int32_t ext, int32_t old_p, int32_t new_p) {
  if (ext < 0) throw std::logic_error("back_rewire on a missing neighbour");
  for (int i = 0; i < 5; ++i) {
    if (pn[ext][i] == old_p) {
      pn[ext][i] = new_p;
      return true;
    }
  }
  return false;
}

bool Triangulation::has_edge(int32_t u, int32_t w) const {
  if (vinc[u].empty() || vinc[w].empty()) return false;
  const bool small_u = vinc[u].size() <= vinc[w].size();
  const int32_t a = small_u ? u : w, b = small_u ? w : u;
  for (int32_t p : vinc[a])
    if (contains(p, b)) return true;
  return false;
}

void Triangulation::common(const int32_t* verts, int n, std::vector<int32_t>& out) const {
  out.clear();
  int best = 0;
  for (int i = 0; i < n; ++i) {
    if (vinc[verts[i]].empty()) return;
    if (vinc[verts[i]].size() < vinc[verts[best]].size()) best = i;
  }
  for (int32_t p : vinc[verts[best]]) {
    bool all = true;
    for (int i = 0; i < n && all; ++i)
      if (i != best && !contains(p, verts[i])) all = false;
    if (all) out.push_back(p);
  }
}

bool Triangulation::has_subsimplex(const int32_t* verts, int n) const {
  int best = 0;
  for (int i = 0; i < n; ++i) {
    if (vinc[verts[i]].empty()) return false;
    if (vinc[verts[i]].size() < vinc[verts[best]].size()) best = i;
  }
  for (int32_t p : vinc[verts[best]]) {
    bool all = true;
    for (int i = 0; i < n && all; ++i)
      if (i != best && !contains(p, verts[i])) all = false;
    if (all) return true;
  }
  return false;
}

void Triangulation::recount_types(int64_t& a, int64_t& b, int64_t& c) const {
  a = b = c = 0;
  for (int32_t p : pent_bag.items) {
    switch (classify(pv[p].data())) {
      case 0: ++a; break;
      case 1: ++b; break;
      default: ++c;
    }
  }
}

int32_t Triangulation::max_vertex_order() const {
  size_t m = 0;
  for (int32_t v : vert_bag.items) m = std::max(m, vinc[v].size());
  return static_cast<int32_t>(m);
}

// ---------------------------------------------------------------------------------------------
// (2,4) / (4,2)
// ---------------------------------------------------------------------------------------------

bool Triangulation::apply_24(int32_t P, const int32_t* face, std::vector<int32_t>& news) {
  news.clear();
  const int32_t Q = get_nbr_across(P, face);
  if (Q == -1 || Q == P) return false;
  int32_t abcd[4] = {face[0], face[1], face[2], face[3]};
  sort_by_key(abcd, 4);
  int32_t e = -1, f = -1;
  int ne = 0, nf = 0;
  for (int i = 0; i < 5; ++i) {
    if (!in(abcd, 4, pv[P][i])) {
      if (ne == 0 || pv[P][i] != e) { e = pv[P][i]; ++ne; }
    }
    if (!in(abcd, 4, pv[Q][i])) {
      if (nf == 0 || pv[Q][i] != f) { f = pv[Q][i]; ++nf; }
    }
  }
  if (ne != 1 || nf != 1) return false;
  if (e == f) return false;
  if (has_edge(e, f)) return false;
  int32_t nvs[4][5];
  for (int k = 0; k < 4; ++k) {
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) nvs[k][m++] = abcd[j];
    nvs[k][3] = e;
    nvs[k][4] = f;
    if (!cdt_ok(nvs[k])) return false;
  }
  int32_t Pext[4], Qext[4];
  for (int k = 0; k < 4; ++k) {
    int32_t fe[4], ff[4];
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) { fe[m] = abcd[j]; ff[m] = abcd[j]; ++m; }
    fe[3] = e;
    ff[3] = f;
    Pext[k] = get_nbr_across(P, fe);
    Qext[k] = get_nbr_across(Q, ff);
  }
  if (dry_) {
    for (int k = 0; k < 4; ++k) tally(*dry_, nvs[k], +1);
    tally(*dry_, pv[P].data(), -1);
    tally(*dry_, pv[Q].data(), -1);
    return true;
  }
  int32_t N[4];
  for (int k = 0; k < 4; ++k) N[k] = add_pentachoron(nvs[k]);
  for (int k = 0; k < 4; ++k) {
    int32_t fe[4], ff[4];
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) { fe[m] = abcd[j]; ff[m] = abcd[j]; ++m; }
    fe[3] = e;
    ff[3] = f;
    set_nbr_across(N[k], fe, Pext[k]);
    back_rewire(Pext[k], P, N[k]);
    set_nbr_across(N[k], ff, Qext[k]);
    back_rewire(Qext[k], Q, N[k]);
  }
  for (int k1 = 0; k1 < 4; ++k1)
    for (int k2 = k1 + 1; k2 < 4; ++k2) {
      int32_t sh[4];
      int m = 0;
      for (int j = 0; j < 4; ++j)
        if (j != k1 && j != k2) sh[m++] = abcd[j];
      sh[2] = e;
      sh[3] = f;
      set_nbr_across(N[k1], sh, N[k2]);
      set_nbr_across(N[k2], sh, N[k1]);
    }
  remove_pentachoron(P);
  remove_pentachoron(Q);
  news.assign(N, N + 4);
  return true;
}

bool Triangulation::apply_42(int32_t e, int32_t f, std::vector<int32_t>& news) {
  news.clear();
  if (vinc[e].empty() || vinc[f].empty()) return false;
  int32_t ef[2] = {e, f};
  std::vector<int32_t> shared;
  common(ef, 2, shared);
  if (shared.size() != 4) return false;
  int32_t outers[4][3];
  int32_t abcd[8];
  int na = 0;
  for (int s = 0; s < 4; ++s) {
    int m = 0;
    for (int i = 0; i < 5; ++i) {
      const int32_t v = pv[shared[s]][i];
      if (v == e || v == f) continue;
      if (m < 3) outers[s][m] = v;
      ++m;
    }
    if (m != 3) return false;
    for (int i = 0; i < 3; ++i)
      if (!in(abcd, na, outers[s][i])) abcd[na++] = outers[s][i];
    if (na > 4) return false;
  }
  if (na != 4) return false;
  sort_by_key(abcd, 4);
  // the outer triangles must be exactly the 4 triangles of abcd (as a set)
  bool seen[4] = {false, false, false, false};
  for (int s = 0; s < 4; ++s) {
    int omit = -1, cnt = 0;
    for (int j = 0; j < 4; ++j)
      if (!in(outers[s], 3, abcd[j])) { omit = j; ++cnt; }
    if (cnt != 1) return false;
    seen[omit] = true;
  }
  if (!(seen[0] && seen[1] && seen[2] && seen[3])) return false;
  // link condition: no pentachoron outside `shared` carries all of abcd
  {
    std::vector<int32_t> inc;
    common(abcd, 4, inc);
    for (int32_t p : inc)
      if (std::find(shared.begin(), shared.end(), p) == shared.end()) return false;
  }
  int32_t new1[5] = {abcd[0], abcd[1], abcd[2], abcd[3], e};
  int32_t new2[5] = {abcd[0], abcd[1], abcd[2], abcd[3], f};
  if (!(cdt_ok(new1) && cdt_ok(new2))) return false;
  int32_t Nw[4];
  for (int s = 0; s < 4; ++s) {
    for (int j = 0; j < 4; ++j)
      if (!in(outers[s], 3, abcd[j])) Nw[j] = shared[s];
  }
  int32_t Pext[4], Qext[4];
  for (int k = 0; k < 4; ++k) {
    int32_t fe[4], ff[4];
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) { fe[m] = abcd[j]; ff[m] = abcd[j]; ++m; }
    fe[3] = e;
    ff[3] = f;
    Pext[k] = get_nbr_across(Nw[k], fe);
    Qext[k] = get_nbr_across(Nw[k], ff);
  }
  if (dry_) {
    tally(*dry_, new1, +1);
    tally(*dry_, new2, +1);
    for (int32_t p : shared) tally(*dry_, pv[p].data(), -1);
    return true;
  }
  const int32_t P = add_pentachoron(new1);
  const int32_t Qp = add_pentachoron(new2);
  set_nbr_across(P, abcd, Qp);
  set_nbr_across(Qp, abcd, P);
  for (int k = 0; k < 4; ++k) {
    int32_t fe[4], ff[4];
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) { fe[m] = abcd[j]; ff[m] = abcd[j]; ++m; }
    fe[3] = e;
    ff[3] = f;
    set_nbr_across(P, fe, Pext[k]);
    back_rewire(Pext[k], Nw[k], P);
    set_nbr_across(Qp, ff, Qext[k]);
    back_rewire(Qext[k], Nw[k], Qp);
  }
  std::sort(shared.begin(), shared.end(), [this](int32_t a, int32_t b) { return pkey[a] < pkey[b]; });
  for (int32_t p : shared) remove_pentachoron(p);
  news = {P, Qp};
  return true;
}

// ---------------------------------------------------------------------------------------------
// (2,8) / (8,2)
// ---------------------------------------------------------------------------------------------

bool Triangulation::apply_28(int32_t P, const int32_t* abcd_in, std::vector<int32_t>& news,
                             int32_t& x) {
  news.clear();
  x = -1;
  int32_t abcd[4] = {abcd_in[0], abcd_in[1], abcd_in[2], abcd_in[3]};
  sort_by_key(abcd, 4);
  const int t = vtime[abcd[0]];
  for (int i = 1; i < 4; ++i)
    if (vtime[abcd[i]] != t) return false;
  const int32_t Q = get_nbr_across(P, abcd);
  if (Q == -1 || Q == P) return false;
  int32_t u = -1, w = -1;
  int nu = 0, nw = 0;
  for (int i = 0; i < 5; ++i) {
    if (!in(abcd, 4, pv[P][i])) { if (nu == 0 || pv[P][i] != u) { u = pv[P][i]; ++nu; } }
    if (!in(abcd, 4, pv[Q][i])) { if (nw == 0 || pv[Q][i] != w) { w = pv[Q][i]; ++nw; } }
  }
  if (nu != 1 || nw != 1) return false;
  const int tu = vtime[u], tw = vtime[w];
  if (tu == t || tw == t || tu == tw) return false;
  int32_t Pext[4], Qext[4];
  for (int k = 0; k < 4; ++k) {
    Pext[k] = nbr_opposite(P, abcd[k]);
    Qext[k] = nbr_opposite(Q, abcd[k]);
  }
  if (dry_) {
    dry_->dN0 += 1;
    dry_->dN41 += 6;  // eight new (4,1) replace two (4,1)
    return true;
  }
  x = new_vertex(t);
  int32_t Nup[4], Ndn[4];
  for (int k = 0; k < 4; ++k) {
    int32_t vs[5];
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) vs[m++] = abcd[j];
    vs[3] = x;
    vs[4] = u;
    Nup[k] = add_pentachoron(vs);
  }
  for (int k = 0; k < 4; ++k) {
    int32_t vs[5];
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) vs[m++] = abcd[j];
    vs[3] = x;
    vs[4] = w;
    Ndn[k] = add_pentachoron(vs);
  }
  for (int k = 0; k < 4; ++k) {
    int32_t fu[4], fw[4], hf[4];
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) { fu[m] = abcd[j]; fw[m] = abcd[j]; hf[m] = abcd[j]; ++m; }
    fu[3] = u;
    fw[3] = w;
    hf[3] = x;
    set_nbr_across(Nup[k], fu, Pext[k]);
    back_rewire(Pext[k], P, Nup[k]);
    set_nbr_across(Ndn[k], fw, Qext[k]);
    back_rewire(Qext[k], Q, Ndn[k]);
    set_nbr_across(Nup[k], hf, Ndn[k]);
    set_nbr_across(Ndn[k], hf, Nup[k]);
  }
  for (int k1 = 0; k1 < 4; ++k1)
    for (int k2 = k1 + 1; k2 < 4; ++k2) {
      int32_t fu[4], fw[4];
      int m = 0;
      for (int j = 0; j < 4; ++j)
        if (j != k1 && j != k2) { fu[m] = abcd[j]; fw[m] = abcd[j]; ++m; }
      fu[2] = x; fu[3] = u;
      fw[2] = x; fw[3] = w;
      set_nbr_across(Nup[k1], fu, Nup[k2]);
      set_nbr_across(Nup[k2], fu, Nup[k1]);
      set_nbr_across(Ndn[k1], fw, Ndn[k2]);
      set_nbr_across(Ndn[k2], fw, Ndn[k1]);
    }
  remove_pentachoron(P);
  remove_pentachoron(Q);
  news.assign(Nup, Nup + 4);
  news.insert(news.end(), Ndn, Ndn + 4);
  return true;
}

bool Triangulation::apply_82(int32_t x, std::vector<int32_t>& news) {
  news.clear();
  if (x < 0 || x >= (int32_t)valloc.size() || !valloc[x]) return false;
  if (vinc[x].size() != 8) return false;
  std::vector<int32_t> pids = vinc[x];
  const int t = vtime[x];
  const int up_t = ((t + 1) % K + K) % K, dn_t = ((t - 1) % K + K) % K;
  // up/dn maps keyed by the sorted spatial triangle; a repeated key shrinks the map (Python dict)
  struct Ent { int32_t tri[3]; int32_t pid; int32_t apex; };
  std::vector<Ent> up, dn;
  auto put = [](std::vector<Ent>& m, const Ent& en) {
    for (auto& o : m)
      if (o.tri[0] == en.tri[0] && o.tri[1] == en.tri[1] && o.tri[2] == en.tri[2]) { o = en; return; }
    m.push_back(en);
  };
  for (int32_t pid : pids) {
    int32_t same[5], ap[5];
    int ns = 0, na = 0;
    for (int i = 0; i < 5; ++i) {
      const int32_t v = pv[pid][i];
      if (v == x) continue;
      if (vtime[v] == t) { if (!in(same, ns, v)) same[ns++] = v; }
      else { if (!in(ap, na, v)) ap[na++] = v; }
    }
    if (ns != 3 || na != 1) return false;
    Ent en;
    sort_by_key(same, 3);
    for (int i = 0; i < 3; ++i) en.tri[i] = same[i];
    en.pid = pid;
    en.apex = ap[0];
    if (vtime[ap[0]] == up_t) put(up, en);
    else if (vtime[ap[0]] == dn_t) put(dn, en);
    else return false;
  }
  if (up.size() != 4 || dn.size() != 4) return false;
  const int32_t u = up[0].apex, w = dn[0].apex;
  for (auto& en : up) if (en.apex != u) return false;
  for (auto& en : dn) if (en.apex != w) return false;
  int32_t abcd[8];
  int na = 0;
  for (auto& en : up)
    for (int i = 0; i < 3; ++i)
      if (!in(abcd, na, en.tri[i])) abcd[na++] = en.tri[i];
  if (na != 4) return false;
  sort_by_key(abcd, 4);
  // set(up) must be all 4 triangles of abcd, and set(up) == set(dn)
  auto find = [](const std::vector<Ent>& m, const int32_t* tri) -> const Ent* {
    for (auto& o : m)
      if (o.tri[0] == tri[0] && o.tri[1] == tri[1] && o.tri[2] == tri[2]) return &o;
    return nullptr;
  };
  const Ent* upk[4];
  const Ent* dnk[4];
  for (int k = 0; k < 4; ++k) {
    int32_t tri[3];
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) tri[m++] = abcd[j];
    upk[k] = find(up, tri);
    dnk[k] = find(dn, tri);
    if (!upk[k] || !dnk[k]) return false;
  }
  int32_t new1[5] = {abcd[0], abcd[1], abcd[2], abcd[3], u};
  int32_t new2[5] = {abcd[0], abcd[1], abcd[2], abcd[3], w};
  if (!(cdt_ok(new1) && cdt_ok(new2))) return false;
  int32_t Pext[4], Qext[4];
  for (int k = 0; k < 4; ++k) {
    Pext[k] = nbr_opposite(upk[k]->pid, x);
    Qext[k] = nbr_opposite(dnk[k]->pid, x);
  }
  if (dry_) {
    dry_->dN0 -= 1;
    tally(*dry_, new1, +1);
    tally(*dry_, new2, +1);
    for (int32_t p : pids) tally(*dry_, pv[p].data(), -1);
    return true;
  }
  const int32_t P = add_pentachoron(new1);
  const int32_t Q = add_pentachoron(new2);
  set_nbr_across(P, abcd, Q);
  set_nbr_across(Q, abcd, P);
  for (int k = 0; k < 4; ++k) {
    int32_t fu[4], fw[4];
    int m = 0;
    for (int j = 0; j < 4; ++j)
      if (j != k) { fu[m] = abcd[j]; fw[m] = abcd[j]; ++m; }
    fu[3] = u;
    fw[3] = w;
    set_nbr_across(P, fu, Pext[k]);
    back_rewire(Pext[k], upk[k]->pid, P);
    set_nbr_across(Q, fw, Qext[k]);
    back_rewire(Qext[k], dnk[k]->pid, Q);
  }
  std::sort(pids.begin(), pids.end(), [this](int32_t a, int32_t b) { return pkey[a] < pkey[b]; });
  for (int32_t p : pids) remove_pentachoron(p);
  free_vertex(x);
  news = {P, Q};
  return true;
}

// ---------------------------------------------------------------------------------------------
// hinge ring, (3,3), (4,6) / (6,4)
// ---------------------------------------------------------------------------------------------

bool Triangulation::hinge_ring(int32_t p, const int32_t* tri_in, std::vector<int32_t>& ring,
                               std::vector<int32_t>& shared) const {
  int32_t tri[3] = {tri_in[0], tri_in[1], tri_in[2]};
  sort_by_key(tri, 3);
  ring.clear();
  shared.clear();
  int32_t others[5];
  int no = 0;
  for (int i = 0; i < 5; ++i)
    if (!in(tri, 3, pv[p][i])) others[no++] = pv[p][i];
  if (no != 2) return false;
  ring.push_back(p);
  int32_t cur = p;
  int32_t cross = others[0];
  for (int it = 0; it < 64; ++it) {
    int32_t face[4] = {tri[0], tri[1], tri[2], cross};
    const int32_t nxt = get_nbr_across(cur, face);
    shared.push_back(cross);
    if (nxt == p) return true;
    if (nxt == -1 || std::find(ring.begin(), ring.end(), nxt) != ring.end()) return false;
    ring.push_back(nxt);
    int32_t nw[5];
    int nn = 0;
    for (int i = 0; i < 5; ++i) {
      const int32_t v = pv[nxt][i];
      if (in(tri, 3, v)) continue;
      if (v != cross) nw[nn++] = v;
    }
    if (nn != 1) return false;
    cross = nw[0];
    cur = nxt;
  }
  return false;
}

namespace {
struct ExtEntry {
  int32_t face[4];  // sorted by slot (set identity only)
  int32_t ext, old;
};
void face_minus(const P5& vs, int32_t drop, int32_t* out) {
  int m = 0;
  for (int i = 0; i < 5; ++i)
    if (vs[i] != drop && m < 4) out[m++] = vs[i];
  std::sort(out, out + 4);
}
const ExtEntry* ext_lookup(const std::vector<ExtEntry>& m, const int32_t* face_sorted) {
  const ExtEntry* hit = nullptr;  // Python dict: the last insertion wins
  for (auto& en : m)
    if (std::equal(en.face, en.face + 4, face_sorted)) hit = &en;
  return hit;
}
}  // namespace

bool Triangulation::apply_33(int32_t pid, const int32_t* tri_in, std::vector<int32_t>& news,
                             int32_t* dual_out) {
  news.clear();
  std::vector<int32_t> ring, shared;
  if (!hinge_ring(pid, tri_in, ring, shared)) return false;
  if (ring.size() != 3) return false;
  int32_t tri[3] = {tri_in[0], tri_in[1], tri_in[2]};
  sort_by_key(tri, 3);
  int32_t dual[3];
  int nd = 0;
  for (int32_t s : shared)
    if (!in(dual, nd, s)) { if (nd == 3) return false; dual[nd++] = s; }
  if (nd != 3) return false;
  sort_by_key(dual, 3);
  if (has_subsimplex(dual, 3)) return false;
  // new pentachora indexed by the edges of tri in combinations order: (0,1), (0,2), (1,2)
  const int E[3][2] = {{0, 1}, {0, 2}, {1, 2}};
  int32_t nvs[3][5];
  for (int k = 0; k < 3; ++k) {
    nvs[k][0] = dual[0]; nvs[k][1] = dual[1]; nvs[k][2] = dual[2];
    nvs[k][3] = tri[E[k][0]]; nvs[k][4] = tri[E[k][1]];
    if (!cdt_ok(nvs[k])) return false;
  }
  std::vector<ExtEntry> ext_map;
  for (int32_t pi : ring)
    for (int h = 0; h < 3; ++h) {
      ExtEntry en;
      face_minus(pv[pi], tri[h], en.face);
      en.ext = nbr_opposite(pi, tri[h]);
      en.old = pi;
      ext_map.push_back(en);
    }
  if (dry_) {
    for (int k = 0; k < 3; ++k) tally(*dry_, nvs[k], +1);
    for (int32_t pi : ring) tally(*dry_, pv[pi].data(), -1);
    return true;
  }
  int32_t M[3];
  for (int k = 0; k < 3; ++k) M[k] = add_pentachoron(nvs[k]);
  for (int vi = 0; vi < 3; ++vi) {
    int es[2], ne = 0;
    for (int k = 0; k < 3; ++k)
      if (E[k][0] == vi || E[k][1] == vi) es[ne++] = k;
    int32_t f[4] = {dual[0], dual[1], dual[2], tri[vi]};
    set_nbr_across(M[es[0]], f, M[es[1]]);
    set_nbr_across(M[es[1]], f, M[es[0]]);
  }
  for (int k = 0; k < 3; ++k)
    for (int di = 0; di < 3; ++di) {
      int32_t fs[4];
      face_minus(pv[M[k]], dual[di], fs);
      const ExtEntry* hit = ext_lookup(ext_map, fs);
      if (hit) {
        set_nbr_across(M[k], fs, hit->ext);
        back_rewire(hit->ext, hit->old, M[k]);
      }
    }
  for (int32_t pi : ring) remove_pentachoron(pi);
  news.assign(M, M + 3);
  for (int i = 0; i < 3; ++i) dual_out[i] = dual[i];
  return true;
}

bool Triangulation::apply_46(int32_t pid, const int32_t* tri_in, std::vector<int32_t>& news,
                             int32_t& alpha, int32_t& beta) {
  news.clear();
  int32_t tri[3] = {tri_in[0], tri_in[1], tri_in[2]};
  sort_by_key(tri, 3);
  const int t = vtime[tri[0]];
  if (vtime[tri[1]] != t || vtime[tri[2]] != t) return false;
  std::vector<int32_t> ring, shared;
  if (!hinge_ring(pid, tri, ring, shared) || ring.size() != 4) return false;
  int pos[4], np = 0;
  for (int i = 0; i < (int)shared.size(); ++i)
    if (vtime[shared[i]] == t) pos[np++] = i;
  const bool p02 = (np == 2 && pos[0] == 0 && pos[1] == 2);
  const bool p13 = (np == 2 && pos[0] == 1 && pos[1] == 3);
  if (!(p02 || p13)) return false;
  alpha = shared[pos[0]];
  beta = shared[pos[1]];
  const int32_t U = p02 ? shared[1] : shared[0];
  const int32_t D = p02 ? shared[3] : shared[2];
  if (vtime[U] == vtime[D] || vtime[U] == t || vtime[D] == t) return false;
  {
    int32_t ab[2] = {alpha, beta};
    if (has_subsimplex(ab, 2)) return false;
  }
  const int E[3][2] = {{0, 1}, {0, 2}, {1, 2}};
  const int32_t AP[2] = {U, D};
  int32_t nvs[6][5];
  for (int k = 0; k < 3; ++k)
    for (int a = 0; a < 2; ++a) {
      int32_t* vs = nvs[2 * k + a];
      vs[0] = tri[E[k][0]]; vs[1] = tri[E[k][1]]; vs[2] = alpha; vs[3] = beta; vs[4] = AP[a];
      if (!cdt_ok(vs)) return false;
    }
  std::vector<ExtEntry> ext_map;
  for (int32_t pi : ring)
    for (int h = 0; h < 3; ++h) {
      ExtEntry en;
      face_minus(pv[pi], tri[h], en.face);
      en.ext = nbr_opposite(pi, tri[h]);
      en.old = pi;
      ext_map.push_back(en);
    }
  if (dry_) {
    for (int i = 0; i < 6; ++i) tally(*dry_, nvs[i], +1);
    for (int32_t pi : ring) tally(*dry_, pv[pi].data(), -1);
    return true;
  }
  int32_t M[6];
  for (int i = 0; i < 6; ++i) M[i] = add_pentachoron(nvs[i]);
  for (int k1 = 0; k1 < 3; ++k1)
    for (int k2 = k1 + 1; k2 < 3; ++k2) {
      int wcount = 0, w = -1;
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
          if (E[k1][i] == E[k2][j]) { ++wcount; w = E[k1][i]; }
      if (wcount != 1) continue;
      for (int a = 0; a < 2; ++a) {
        int32_t f[4] = {tri[w], alpha, beta, AP[a]};
        set_nbr_across(M[2 * k1 + a], f, M[2 * k2 + a]);
        set_nbr_across(M[2 * k2 + a], f, M[2 * k1 + a]);
      }
    }
  for (int k = 0; k < 3; ++k) {
    int32_t f[4] = {tri[E[k][0]], tri[E[k][1]], alpha, beta};
    set_nbr_across(M[2 * k], f, M[2 * k + 1]);
    set_nbr_across(M[2 * k + 1], f, M[2 * k]);
  }
  for (int i = 0; i < 6; ++i)
    for (int32_t xv : {alpha, beta}) {
      int32_t fs[4];
      face_minus(pv[M[i]], xv, fs);
      const ExtEntry* hit = ext_lookup(ext_map, fs);
      if (hit) {
        set_nbr_across(M[i], fs, hit->ext);
        back_rewire(hit->ext, hit->old, M[i]);
      }
    }
  for (int32_t pi : ring) remove_pentachoron(pi);
  news.assign(M, M + 6);
  return true;
}

bool Triangulation::apply_64(int32_t alpha, int32_t beta, std::vector<int32_t>& news,
                             int32_t* tri_out) {
  news.clear();
  if (alpha == beta) return false;
  if (!valloc[alpha] || !valloc[beta]) return false;
  if (vtime[alpha] != vtime[beta]) return false;
  const int t = vtime[alpha];
  const int up_t = ((t + 1) % K + K) % K, dn_t = ((t - 1) % K + K) % K;
  int32_t ab[2] = {alpha, beta};
  std::vector<int32_t> shared;
  common(ab, 2, shared);
  if (shared.size() != 6) return false;
  struct Ent { int32_t e[2]; int32_t pid; int32_t apex; };
  std::vector<Ent> up, dn;
  auto put = [](std::vector<Ent>& m, const Ent& en) {
    for (auto& o : m)
      if (o.e[0] == en.e[0] && o.e[1] == en.e[1]) { o = en; return; }
    m.push_back(en);
  };
  for (int32_t pid : shared) {
    int32_t sp[5], ap[5];
    int ns = 0, na = 0;
    for (int i = 0; i < 5; ++i) {
      const int32_t v = pv[pid][i];
      if (v == alpha || v == beta) continue;
      if (vtime[v] == t) { if (!in(sp, ns, v)) sp[ns++] = v; }
      else { if (!in(ap, na, v)) ap[na++] = v; }
    }
    if (ns != 2 || na != 1) return false;
    sort_by_key(sp, 2);
    Ent en{{sp[0], sp[1]}, pid, ap[0]};
    if (vtime[ap[0]] == up_t) put(up, en);
    else if (vtime[ap[0]] == dn_t) put(dn, en);
    else return false;
  }
  if (up.size() != 3 || dn.size() != 3) return false;
  const int32_t U = up[0].apex, D = dn[0].apex;
  for (auto& en : up) if (en.apex != U) return false;
  for (auto& en : dn) if (en.apex != D) return false;
  int32_t tri[6];
  int nt = 0;
  for (auto& en : up)
    for (int i = 0; i < 2; ++i)
      if (!in(tri, nt, en.e[i])) tri[nt++] = en.e[i];
  if (nt != 3) return false;
  sort_by_key(tri, 3);
  auto find = [](const std::vector<Ent>& m, int32_t a, int32_t b) -> bool {
    for (auto& o : m)
      if (o.e[0] == a && o.e[1] == b) return true;
    return false;
  };
  // set(up) == set(dn) == the 3 edges of tri
  const int E[3][2] = {{0, 1}, {0, 2}, {1, 2}};
  for (int k = 0; k < 3; ++k) {
    if (!find(up, tri[E[k][0]], tri[E[k][1]])) return false;
    if (!find(dn, tri[E[k][0]], tri[E[k][1]])) return false;
  }
  if (has_subsimplex(tri, 3)) return false;
  const int32_t SP[2] = {alpha, beta};
  const int32_t AP[2] = {U, D};
  int32_t nvs[4][5];
  for (int s = 0; s < 2; ++s)
    for (int a = 0; a < 2; ++a) {
      int32_t* vs = nvs[2 * s + a];
      vs[0] = tri[0]; vs[1] = tri[1]; vs[2] = tri[2]; vs[3] = SP[s]; vs[4] = AP[a];
      if (!cdt_ok(vs)) return false;
    }
  std::vector<ExtEntry> ext_map;
  for (auto* m : {&up, &dn})
    for (auto& en : *m)
      for (int32_t xv : {alpha, beta}) {
        ExtEntry x;
        face_minus(pv[en.pid], xv, x.face);
        x.ext = nbr_opposite(en.pid, xv);
        x.old = en.pid;
        ext_map.push_back(x);
      }
  if (dry_) {
    for (int i = 0; i < 4; ++i) tally(*dry_, nvs[i], +1);
    for (int32_t p : shared) tally(*dry_, pv[p].data(), -1);
    return true;
  }
  int32_t M[4];
  for (int i = 0; i < 4; ++i) M[i] = add_pentachoron(nvs[i]);
  for (int a = 0; a < 2; ++a) {
    int32_t f[4] = {tri[0], tri[1], tri[2], AP[a]};
    set_nbr_across(M[0 + a], f, M[2 + a]);
    set_nbr_across(M[2 + a], f, M[0 + a]);
  }
  for (int s = 0; s < 2; ++s) {
    int32_t f[4] = {tri[0], tri[1], tri[2], SP[s]};
    set_nbr_across(M[2 * s + 0], f, M[2 * s + 1]);
    set_nbr_across(M[2 * s + 1], f, M[2 * s + 0]);
  }
  for (int i = 0; i < 4; ++i)
    for (int k = 0; k < 3; ++k) {
      int32_t fs[4];
      face_minus(pv[M[i]], tri[k], fs);
      const ExtEntry* hit = ext_lookup(ext_map, fs);
      if (hit) {
        set_nbr_across(M[i], fs, hit->ext);
        back_rewire(hit->ext, hit->old, M[i]);
      }
    }
  std::sort(shared.begin(), shared.end(), [this](int32_t a, int32_t b) { return pkey[a] < pkey[b]; });
  for (int32_t p : shared) remove_pentachoron(p);
  news.assign(M, M + 4);
  for (int i = 0; i < 3; ++i) tri_out[i] = tri[i];
  return true;
}

// ---------------------------------------------------------------------------------------------
// filters
// ---------------------------------------------------------------------------------------------

bool Triangulation::strictness_ok(const std::vector<int32_t>& news, int level) const {
  if (level <= 0) return true;
  // affected = new pentachora and their live neighbours (order irrelevant: pure check)
  auto check = [&](int32_t p) {
    const P5& ns = pn[p];
    for (int i = 0; i < 5; ++i)
      if (ns[i] == p) return false;  // tadpole
    if (level >= 2) {
      for (int i = 0; i < 5; ++i)
        for (int j = i + 1; j < 5; ++j)
          if (ns[i] == ns[j]) return false;  // self-energy
    }
    return true;
  };
  for (int32_t p : news) {
    if (!check(p)) return false;
    for (int i = 0; i < 5; ++i) {
      const int32_t q = pn[p][i];
      if (alive(q) && !check(q)) return false;
    }
  }
  return true;
}

bool Triangulation::causal_slice_ok(const std::vector<int32_t>& news) const {
  std::vector<int32_t> com;
  for (int32_t pid : news) {
    if (!alive(pid)) continue;
    const P5& vs = pv[pid];
    for (int i = 0; i < 5; ++i)
      for (int j = i + 1; j < 5; ++j)
        for (int k = j + 1; k < 5; ++k) {
          const int t = vtime[vs[i]];
          if (vtime[vs[j]] != t || vtime[vs[k]] != t) continue;
          const int32_t tri[3] = {vs[i], vs[j], vs[k]};
          common(tri, 3, com);
          // distinct spatial tetrahedra (as vertex sets) of slice t containing tri
          int32_t tets[16][4];
          int nt = 0;
          for (int32_t q : com) {
            int32_t same[5];
            int ns = 0;
            for (int a = 0; a < 5; ++a)
              if (vtime[pv[q][a]] == t) same[ns++] = pv[q][a];
            if (ns != 4) continue;
            std::sort(same, same + 4);
            bool dup = false;
            for (int a = 0; a < nt && !dup; ++a)
              if (std::equal(tets[a], tets[a] + 4, same)) dup = true;
            if (!dup) {
              if (nt == 16) return false;
              std::copy(same, same + 4, tets[nt++]);
            }
          }
          if (nt != 2) return false;
          const int up = ((t + 1) % K + K) % K, dn = ((t - 1) % K + K) % K;
          for (int a = 0; a < nt; ++a) {
            int apex_t[8];
            int na = 0;
            bool too_many = false;
            for (int32_t q : com) {
              int restc = 0, rest = -1;
              bool all = true;
              for (int b = 0; b < 4; ++b)
                if (!contains(q, tets[a][b])) { all = false; break; }
              if (!all) continue;
              for (int b = 0; b < 5; ++b)
                if (!in(tets[a], 4, pv[q][b])) { ++restc; rest = pv[q][b]; }
              if (restc == 1) {
                if (na == 8) { too_many = true; break; }
                apex_t[na++] = vtime[rest];
              }
            }
            if (too_many || na != 2) return false;
            const bool has_up = (apex_t[0] == up || apex_t[1] == up);
            const bool has_dn = (apex_t[0] == dn || apex_t[1] == dn);
            // set(apex_t) == {up, dn}
            if (!(has_up && has_dn)) return false;
            for (int b = 0; b < 2; ++b)
              if (apex_t[b] != up && apex_t[b] != dn) return false;
          }
        }
  }
  return true;
}

// ---------------------------------------------------------------------------------------------
// proposal (v6_cdt_run.propose_and_apply) and Hastings factors
// ---------------------------------------------------------------------------------------------

double hastings_log(Move mt, int64_t N4, int64_t N0) {
  const double n4 = static_cast<double>(N4), n0 = static_cast<double>(N0);
  switch (mt) {
    case Move::M24: return std::log(n4) - std::log(n4 + 2);
    case Move::M42: return std::log(n4) - std::log(n4 - 2);
    case Move::M28: return std::log(5 * n4) - std::log(2 * (n0 + 1));
    case Move::M82: return std::log(2 * n0) - std::log(5 * (n4 - 6));
    case Move::M46: return std::log(3 * n4) - std::log(2 * (n4 + 2));
    case Move::M64: return std::log(2 * n4) - std::log(3 * (n4 - 2));
    default: return 0.0;
  }
}

void Triangulation::choose_site(Rng& rng, Site& st) {
  st.mt = static_cast<Move>(rng.integers(7));
  st.P = pent_bag.pick(rng);
  const P5 vs = pv[st.P];
  int idx[5];
  st.pre_ok = true;
  switch (st.mt) {
    case Move::M24:
    case Move::M28:
      rng.choice(5, 4, idx);
      for (int i = 0; i < 4; ++i) st.v[i] = vs[idx[i]];
      st.n = 4;
      sort_by_key(st.v, 4);
      if (st.mt == Move::M28)
        st.pre_ok = vtime[st.v[0]] == vtime[st.v[1]] && vtime[st.v[0]] == vtime[st.v[2]] &&
                    vtime[st.v[0]] == vtime[st.v[3]];
      break;
    case Move::M42:
    case Move::M64:
      rng.choice(5, 2, idx);
      st.v[0] = vs[idx[0]];
      st.v[1] = vs[idx[1]];
      st.n = 2;
      sort_by_key(st.v, 2);
      if (st.mt == Move::M64) st.pre_ok = vtime[st.v[0]] == vtime[st.v[1]];
      break;
    case Move::M82:
      st.v[0] = vert_bag.pick(rng);
      st.n = 1;
      break;
    case Move::M33:
    case Move::M46:
      rng.choice(5, 3, idx);
      for (int i = 0; i < 3; ++i) st.v[i] = vs[idx[i]];
      st.n = 3;
      sort_by_key(st.v, 3);
      if (st.mt == Move::M46) st.pre_ok = vtime[st.v[0]] == vtime[st.v[1]] && vtime[st.v[0]] == vtime[st.v[2]];
      break;
  }
}

bool Triangulation::apply_site(const Site& st, std::vector<int32_t>& news, Undo& undo) {
  if (!st.pre_ok) return false;
  undo = Undo{};
  switch (st.mt) {
    case Move::M24: {
      if (!apply_24(st.P, st.v, news)) return false;
      if (dry_) return true;
      int32_t ef[2], ne = 0;
      for (int i = 0; i < 5 && ne < 2; ++i) {
        const int32_t v = pv[news[0]][i];
        if (contains(news[1], v) && contains(news[2], v) && contains(news[3], v)) ef[ne++] = v;
      }
      sort_by_key(ef, 2);
      undo.type = Move::M42;
      undo.a = ef[0];
      undo.b = ef[1];
      return true;
    }
    case Move::M42: {
      if (!apply_42(st.v[0], st.v[1], news)) return false;
      if (dry_) return true;
      undo.type = Move::M24;
      undo.a = news[0];
      int n = 0;
      for (int i = 0; i < 5; ++i)
        if (contains(news[1], pv[news[0]][i])) undo.vs[n++] = pv[news[0]][i];
      undo.n = n;
      return true;
    }
    case Move::M28: {
      int32_t x;
      if (!apply_28(st.P, st.v, news, x)) return false;
      if (dry_) return true;
      undo.type = Move::M82;
      undo.a = x;
      return true;
    }
    case Move::M82: {
      if (!apply_82(st.v[0], news)) return false;
      if (dry_) return true;
      undo.type = Move::M28;
      undo.a = news[0];
      int n = 0;
      for (int i = 0; i < 5; ++i)
        if (contains(news[1], pv[news[0]][i])) undo.vs[n++] = pv[news[0]][i];
      undo.n = n;
      return true;
    }
    case Move::M33: {
      int32_t dual[3];
      if (!apply_33(st.P, st.v, news, dual)) return false;
      if (dry_) return true;
      undo.type = Move::M33;
      undo.a = news[0];
      undo.vs[0] = dual[0]; undo.vs[1] = dual[1]; undo.vs[2] = dual[2];
      undo.n = 3;
      return true;
    }
    case Move::M46: {
      int32_t a, b;
      if (!apply_46(st.P, st.v, news, a, b)) return false;
      if (dry_) return true;
      undo.type = Move::M64;
      undo.a = a;
      undo.b = b;
      return true;
    }
    case Move::M64: {
      int32_t tri[3];
      if (!apply_64(st.v[0], st.v[1], news, tri)) return false;
      if (dry_) return true;
      undo.type = Move::M46;
      undo.a = news[0];
      undo.vs[0] = tri[0]; undo.vs[1] = tri[1]; undo.vs[2] = tri[2];
      undo.n = 3;
      return true;
    }
  }
  return false;
}

bool Triangulation::passes_filters(const std::vector<int32_t>& news, int strictness, bool causal) const {
  if (!strictness_ok(news, strictness)) return false;
  if (causal && !causal_slice_ok(news)) return false;
  return true;
}

bool Triangulation::propose_and_apply(Rng& rng, int strictness, bool causal, Move& mt, Undo& undo) {
  Site st;
  choose_site(rng, st);
  mt = st.mt;
  std::vector<int32_t>& news = scratch_;
  if (!apply_site(st, news, undo)) return false;
  if (!passes_filters(news, strictness, causal)) {
    if (!apply_undo(undo)) throw std::logic_error("undo failed after a filter rejection");
    return false;
  }
  return true;
}

bool Triangulation::apply_undo(const Undo& u) {
  std::vector<int32_t> news;
  switch (u.type) {
    case Move::M42: return apply_42(u.a, u.b, news);
    case Move::M24: {
      int32_t f[4] = {u.vs[0], u.vs[1], u.vs[2], u.vs[3]};
      sort_by_key(f, 4);
      return apply_24(u.a, f, news);
    }
    case Move::M82: return apply_82(u.a, news);
    case Move::M28: {
      int32_t f[4] = {u.vs[0], u.vs[1], u.vs[2], u.vs[3]};
      sort_by_key(f, 4);
      int32_t x;
      return apply_28(u.a, f, news, x);
    }
    case Move::M33: {
      int32_t d[3];
      return apply_33(u.a, u.vs, news, d);
    }
    case Move::M64: {
      int32_t tri[3];
      return apply_64(u.a, u.b, news, tri);
    }
    case Move::M46: {
      int32_t a, b;
      int32_t tri[3] = {u.vs[0], u.vs[1], u.vs[2]};
      sort_by_key(tri, 3);
      return apply_46(u.a, tri, news, a, b);
    }
  }
  return false;
}

// ---------------------------------------------------------------------------------------------
// passive winding markers (t3_cdt_protocol.WindingMarkers.update)
// Pending vertices are visited in ascending id order (Python visits its set in hash order).
// ---------------------------------------------------------------------------------------------

void Triangulation::marker_update() {
  if (!markers_on) return;
  std::vector<int32_t> pending;
  for (int32_t v : vert_bag.items)
    if (!has_theta[v]) pending.push_back(v);
  std::sort(pending.begin(), pending.end(), [this](int32_t a, int32_t b) { return vkey[a] < vkey[b]; });
  std::vector<int32_t> same, reliable, sources;
  for (int pass = 0; pass < 5 && !pending.empty(); ++pass) {
    std::vector<int32_t> remaining;
    bool any = false;
    for (int32_t v : pending) {
      same.clear();
      for (int32_t p : vinc[v])
        for (int i = 0; i < 5; ++i) {
          const int32_t w = pv[p][i];
          if (w != v && vtime[w] == vtime[v] && has_theta[w]) same.push_back(w);
        }
      std::sort(same.begin(), same.end(), [this](int32_t a, int32_t b) { return vkey[a] < vkey[b]; });
      same.erase(std::unique(same.begin(), same.end()), same.end());
      if (same.empty()) {
        remaining.push_back(v);
        continue;
      }
      reliable.clear();
      for (int32_t w : same)
        if (!uncertain[w]) reliable.push_back(w);
      const std::vector<int32_t>& src = reliable.empty() ? same : reliable;
      std::complex<double> z[3] = {0.0, 0.0, 0.0};
      for (int32_t w : src)
        for (int a = 0; a < 3; ++a) z[a] += std::exp(std::complex<double>(0.0, 2.0 * M_PI * theta[w][a]));
      double res_min = 1e300;
      bool degenerate = false;
      for (int a = 0; a < 3; ++a) {
        z[a] /= static_cast<double>(src.size());
        const double r = std::abs(z[a]);
        res_min = std::min(res_min, r);
        if (r < 1e-8) degenerate = true;
      }
      minimum_resultant = std::min(minimum_resultant, res_min);
      if (degenerate) {
        // medoid of the source values under the circular distance
        size_t best = 0;
        double best_d = 1e300;
        for (size_t i = 0; i < src.size(); ++i) {
          double d = 0.0;
          for (size_t j = 0; j < src.size(); ++j)
            for (int a = 0; a < 3; ++a) {
              const double diff = std::fabs(pymod1(theta[src[i]][a] - theta[src[j]][a] + 0.5) - 0.5);
              d += diff * diff;
            }
          if (d < best_d) { best_d = d; best = i; }
        }
        theta[v] = theta[src[best]];
        uncertain[v] = 1;
        ++ambiguous_assignments;
      } else {
        for (int a = 0; a < 3; ++a) theta[v][a] = pymod1(std::arg(z[a]) / (2.0 * M_PI));
        if (reliable.empty()) uncertain[v] = 1;
      }
      has_theta[v] = 1;
      any = true;
    }
    pending.swap(remaining);
    if (!any) break;
  }
  if (!pending.empty()) {
    assignment_failures += static_cast<int64_t>(pending.size());
    throw std::runtime_error("could not assign winding markers to " + std::to_string(pending.size()) +
                             " vertices");
  }
}

}  // namespace cdt
