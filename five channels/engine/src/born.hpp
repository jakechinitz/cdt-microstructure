// cdt4 -- the Born-record (Many-Pasts) measure on the CDT host: a C++ port of born_run.py.
//
// Rule (REGISTRATION_record_measure.md, unchanged):
//   * a geometry move carries the bare Regge weight (the cdt4 action with its N41 pin);
//   * the face registers a move removes are exported (their labels are deleted);
//   * the registers it creates are prepared from the conditional native distribution
//       P(interior | boundary) ~ prod_{new spatial tets} exp(-eta K^2), strict injectivity;
//   * if no injective interior filling exists, the move does not occur (the gate);
//   * at fixed geometry the labels follow the native heat bath, E = eta K^2 + lam * collisions;
//   * no label weight enters the geometry acceptance;
//   * k4 follows the pin-residual feedback of tune_dec.py / born_run.py.
//
// Labels live on the spatial triangles (keys: sorted triples of vertex keys = Python vids) and are
// checkpointed in the Python FaceLabels format, so either engine can resume the other's run.
#pragma once

#include <string>

namespace cdt {

// Runs a chain from a JSON config (see born.cpp for the keys). Returns 0 on success.
int run_born(const std::string& config_path);

}  // namespace cdt
