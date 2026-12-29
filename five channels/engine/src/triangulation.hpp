// cdt4 -- 4D causal dynamical triangulation in the gluing representation.
//
// A port of the v6 Python engine (v6_cdt.py, v6_cdt_moves.py, v6_cdt_run.py). Semantics are kept
// identical; only storage differs:
//   * pentachora and vertices live in slots with free lists; every object also carries the
//     monotonic id the Python engine would have given it (pkey, vkey), which fixes all orderings
//     (vertex order inside a pentachoron, removal order) and is what checkpoints export;
//   * the incidence sets vinc[v] are small vectors, and every set operation of the Python code is
//     done by scanning the incidence list of one vertex.
// Iteration orders that the Python engine leaves to its hash tables (new pentachora over the
// vertices of a tetrahedron, removal of the old ones) are fixed here to ascending id order. They
// change only labels and bag order, never the transition probabilities.
#pragma once

#include <array>
#include <functional>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "rng.hpp"

namespace cdt {

using P5 = std::array<int32_t, 5>;

struct Bag {
  std::vector<int32_t> items;
  std::vector<int32_t>* pos = nullptr;  // slot -> index in items, -1 if absent

  void add(int32_t x) {
    if ((*pos)[x] >= 0) return;
    (*pos)[x] = static_cast<int32_t>(items.size());
    items.push_back(x);
  }
  void discard(int32_t x) {
    const int32_t i = (*pos)[x];
    if (i < 0) return;
    (*pos)[x] = -1;
    const int32_t last = items.back();
    items.pop_back();
    if (i < static_cast<int32_t>(items.size())) {
      items[i] = last;
      (*pos)[last] = i;
    }
  }
  int32_t pick(Rng& rng) const { return items[rng.integers(items.size())]; }
  size_t size() const { return items.size(); }
};

enum class Move : int { M24 = 0, M42, M28, M82, M33, M46, M64 };
static const char* const kMoveNames[7] = {"(2,4)", "(4,2)", "(2,8)", "(8,2)",
                                          "(3,3)", "(4,6)", "(6,4)"};

// A pending inverse, exactly the undo closures of v6_cdt_run.propose_and_apply.
struct Undo {
  Move type;
  int32_t a = -1, b = -1;       // slots (vertex or pentachoron, depending on the move)
  int32_t vs[4] = {-1, -1, -1, -1};
  int n = 0;
};

double hastings_log(Move mt, int64_t N4, int64_t N0);

class Triangulation {
 public:
  int K = 0;

  // --- pentachora (slots) ---
  std::vector<P5> pv;              // vertex slots, sorted by vkey
  std::vector<P5> pn;              // neighbour pentachoron slots; pn[p][i] across face opposite pv[p][i]
  std::vector<uint64_t> pkey;      // monotonic id (Python pid)
  std::vector<int32_t> pbagpos;    // position in pent_bag, -1 when the slot is free
  std::vector<int32_t> pfree;
  Bag pent_bag;

  // --- vertices (slots) ---
  std::vector<int32_t> vtime;
  std::vector<uint64_t> vkey;      // monotonic id (Python vid)
  std::vector<std::vector<int32_t>> vinc;  // pentachora containing the vertex
  std::vector<int32_t> vbagpos;
  std::vector<uint8_t> valloc;     // slot holds a vertex (Python: vid in vtime)
  std::vector<int32_t> vfree;
  Bag vert_bag;

  // --- passive winding markers (t3_cdt_protocol.WindingMarkers) ---
  bool markers_on = false;
  int marker_side = 0;
  std::vector<std::array<double, 3>> theta;
  std::vector<uint8_t> has_theta, uncertain;
  int64_t assignment_failures = 0, ambiguous_assignments = 0;
  double minimum_resultant = 1.0;

  uint64_t next_pid = 0, next_vid = 0;
  int64_t n41 = 0, n32 = 0, nother = 0;

  Triangulation() {
    pent_bag.pos = &pbagpos;
    vert_bag.pos = &vbagpos;
  }
  Triangulation(const Triangulation&) = delete;
  Triangulation& operator=(const Triangulation&) = delete;

  // --- construction ---
  int32_t new_vertex(int time);                  // Python new_vertex: no incidence yet
  int32_t new_vertex_with_key(int time, uint64_t key);
  int32_t add_pentachoron(const int32_t* vs);    // 5 vertex slots, any order
  int32_t add_pentachoron_with_key(const int32_t* vs, uint64_t key);
  void remove_pentachoron(int32_t p);
  // Optional observer, called at the start of remove_pentachoron (vertices still valid). Used by the
  // Born-record gate (born.cpp) to see which pentachora a move removes. Null: no effect.
  std::function<void(int32_t)> on_remove;
  void free_vertex(int32_t v);                   // Python: del T.vtime[x]

  // --- queries ---
  int64_t N4() const { return static_cast<int64_t>(pent_bag.size()); }
  int64_t N0() const { return static_cast<int64_t>(vert_bag.size()); }
  bool alive(int32_t p) const { return p >= 0 && p < (int32_t)pbagpos.size() && pbagpos[p] >= 0; }
  bool contains(int32_t p, int32_t v) const {
    const P5& a = pv[p];
    return a[0] == v || a[1] == v || a[2] == v || a[3] == v || a[4] == v;
  }
  int index_of(int32_t p, int32_t v) const {
    for (int i = 0; i < 5; ++i)
      if (pv[p][i] == v) return i;
    return -1;
  }
  // Python _drop_index: index of the first vertex of p not in the 4-face; -1 -> Python index -1.
  int drop_index(int32_t p, const int32_t* face) const;
  int32_t get_nbr_across(int32_t p, const int32_t* face) const;
  void set_nbr_across(int32_t p, const int32_t* face, int32_t q);
  int32_t nbr_opposite(int32_t p, int32_t v) const { return pn[p][index_of(p, v)]; }
  bool back_rewire(int32_t ext, int32_t old_p, int32_t new_p);
  bool has_edge(int32_t u, int32_t w) const;
  bool has_subsimplex(const int32_t* verts, int n) const;
  // pentachora containing all of verts[0..n): scan the incidence list of verts[0]
  void common(const int32_t* verts, int n, std::vector<int32_t>& out) const;
  int classify(const int32_t* vs) const;          // 0: (4,1), 1: (3,2), 2: other
  bool cdt_ok(const int32_t* vs) const;           // Python _cdt_ok
  void sort_by_key(int32_t* vs, int n) const;

  // --- moves (exact ports; return ok, fill new pentachora) ---
  bool apply_24(int32_t P, const int32_t* face, std::vector<int32_t>& news);
  bool apply_42(int32_t e, int32_t f, std::vector<int32_t>& news);
  bool apply_28(int32_t P, const int32_t* abcd, std::vector<int32_t>& news, int32_t& x);
  bool apply_82(int32_t x, std::vector<int32_t>& news);
  bool apply_33(int32_t p, const int32_t* tri, std::vector<int32_t>& news, int32_t* dual);
  bool apply_46(int32_t p, const int32_t* tri, std::vector<int32_t>& news, int32_t& alpha,
                int32_t& beta);
  bool apply_64(int32_t alpha, int32_t beta, std::vector<int32_t>& news, int32_t* tri);
  bool hinge_ring(int32_t p, const int32_t* tri, std::vector<int32_t>& ring,
                  std::vector<int32_t>& shared) const;

  // --- proposal and filters (v6_cdt_run.propose_and_apply) ---
  struct Site {
    Move mt = Move::M24;
    int32_t P = -1;
    int32_t v[4] = {-1, -1, -1, -1};
    int n = 0;
    bool pre_ok = false;  // the same-time tests propose_and_apply makes before calling a move
  };
  void choose_site(Rng& rng, Site& st);  // every random draw of a proposal, in the Python order
  bool apply_site(const Site& st, std::vector<int32_t>& news, Undo& undo);
  bool passes_filters(const std::vector<int32_t>& news, int strictness, bool causal) const;
  bool strictness_ok(const std::vector<int32_t>& news, int level) const;
  bool causal_slice_ok(const std::vector<int32_t>& news) const;
  bool propose_and_apply(Rng& rng, int strictness, bool causal, Move& mt, Undo& undo);
  bool apply_undo(const Undo& u);

  // --- markers ---
  void marker_update();  // throws on assignment failure

  // --- dry run: when set, an apply_* call stops after all validity checks, before any mutation,
  //     and reports the change of (N0, N41, N32) the move would make. Used by the fast proposal.
  struct CountDelta { int64_t dN0 = 0, dN41 = 0, dN32 = 0; };
  CountDelta* dry_ = nullptr;
  void tally(CountDelta& d, const int32_t* vs, int sign) const {
    switch (classify(vs)) {
      case 0: d.dN41 += sign; break;
      case 1: d.dN32 += sign; break;
      default: break;
    }
  }
  // Fast proposal: identical transition kernel to propose_and_apply + Metropolis, but the
  // acceptance draw is made before the surgery, so rejected moves cost no surgery. Returns true
  // when a move was accepted; dS receives the action change.
  template <class ActionDelta>
  int propose_fast(Rng& rng, int strictness, bool causal, double beta, ActionDelta action_delta, Move& mt) {
    // returns 0: invalid site, 1: valid but rejected (no surgery or filter undo), 2: accepted
    Site st;
    choose_site(rng, st);
    mt = st.mt;
    CountDelta d;
    Undo undo;
    dry_ = &d;
    const bool valid = apply_site(st, scratch_, undo);
    dry_ = nullptr;
    if (!valid) return 0;
    const double dS = action_delta(d.dN0, d.dN41, d.dN32);
    const double H = hastings_log(mt, N4(), N0());
    if (!(rng.random() < std::exp(std::min(50.0, -beta * dS + H)))) {
      // Reference mode rejects a valid (8,2) by undoing it: the (2,8) undo recreates the vertex
      // with a fresh id, so the marker update reassigns it from its slice neighbours at the end
      // of the sweep. Reproduce that marker effect here (geometry is untouched in both modes).
      if (mt == Move::M82 && markers_on) refresh_vertex(st.v[0]);
      return 1;
    }
    if (!apply_site(st, scratch_, undo)) throw std::logic_error("move failed after a successful dry run");
    if (!passes_filters(scratch_, strictness, causal)) {
      if (!apply_undo(undo)) throw std::logic_error("undo failed after a filter rejection");
      return 1;
    }
    return 2;
  }

  // The vertex a reference-mode (8,2) rejection would have recreated: fresh id (it sorts last in its
  // pentachora and in the marker pass), moved to the end of the vertex bag, marker unassigned.
  void refresh_vertex(int32_t x) {
    vkey[x] = next_vid++;
    for (int32_t p : vinc[x]) {
      int i = index_of(p, x);
      for (; i < 4; ++i) {  // x now has the largest key: rotate it (and its opposite neighbour) to the end
        std::swap(pv[p][i], pv[p][i + 1]);
        std::swap(pn[p][i], pn[p][i + 1]);
      }
    }
    vert_bag.discard(x);
    vert_bag.add(x);
    has_theta[x] = 0;
    uncertain[x] = 0;
  }

  // --- integrity ---
  void recount_types(int64_t& a, int64_t& b, int64_t& c) const;
  int32_t max_vertex_order() const;

 private:
  int32_t alloc_pent_slot();
  std::vector<int32_t> scratch_;
};

double hastings_log(Move mt, int64_t N4, int64_t N0);

}  // namespace cdt
