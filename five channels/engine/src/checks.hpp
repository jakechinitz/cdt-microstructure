// cdt4 -- independent verification (ports of v6_cdt.gluing_audit / verify, v5_cdt_link link
// conditions, v6_cdt_moves.causal_slice_report) and geometry diagnostics.
#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "triangulation.hpp"

namespace cdt {

struct GluingAudit {
  int64_t N4 = 0, glued_slots = 0, bad_neighbor_pointers = 0, tadpoles = 0, self_energy_pairs = 0;
  int64_t face_vertex_mismatch = 0, dup_pentachora = 0, degenerate_pentachora = 0;
  bool all_faces_glued = false, connected = false, is_simplicial = false;
};

struct VerifyReport {
  GluingAudit gluing;
  bool ok_gluing_only = false;
  int64_t types[3] = {0, 0, 0};
  bool running_counts_match = false;
  int64_t f_vector[5] = {0, 0, 0, 0, 0};
  int64_t euler_char = 0;
  bool links_checked = false;
  int64_t link_failures = -1;  // -1: not checked or unreliable (generalized)
  bool ok = false;
};

struct FoliationReport {
  int64_t bad_triangles = 0;
  std::map<int64_t, int64_t> incidence_hist;
  int64_t same_side = 0;
};

GluingAudit gluing_audit(const Triangulation& T);
VerifyReport verify(const Triangulation& T, bool check_links);
int64_t count_link_failures(const Triangulation& T);
FoliationReport causal_slice_report(const Triangulation& T);
std::vector<int64_t> volume_profile(const Triangulation& T);
double hausdorff_dim(const Triangulation& T, uint64_t seed, int n_centers = 24, int maxr = 64);

}  // namespace cdt
