// cdt4 -- the Monte Carlo driver (port of v6_run_lib.run with the production per-sweep hook).
#pragma once

#include <string>

#include "checkpoint.hpp"

namespace cdt {

struct RunConfig {
  // couplings: S = -(k0 + 6 Delta) N0 + k4 (N41 + N32) + Delta N41 + eps (N41 - target_N41)^2
  double k0 = 0, Delta = 0, k4 = 0, eps = 0, beta = 1.0;
  int64_t target_N41 = 0;
  int strictness = 2;
  bool causal = true;
  std::string markers = "auto";        // auto: on when the input carries t3 markers
  std::string mode = "fast";           // fast: draw acceptance before surgery (same kernel);
                                       // reference: the Python engine's order, bit for bit

  std::string input;                   // checkpoint to start from (.json or .json.gz)
  std::string output;                  // checkpoint written every checkpoint_every sweeps and at stop
  uint64_t seed = 0;
  bool reseed = false;                 // ignore a stored RNG state and seed from `seed`
  int64_t sweeps = 0;                  // run this many sweeps ...
  int64_t to_sweep = -1;               // ... or until the chain's sweep counter reaches this value

  int64_t checkpoint_every = 64;
  int64_t audit_every = 64;            // gluing + type recount + foliation audit (0: off)
  int64_t links_every = 640;           // full vertex-link audit (0: off)
  int64_t diag_every = 64;             // volume profile and Hausdorff estimate in the log (0: off)
  bool final_full_audit = false;       // links at the end of the run

  std::string volume_csv;              // one row per sweep (appended; truncated past the start sweep)
  std::string log_path;                // JSON lines: audits, diagnostics, acceptance
  int64_t snapshot_every = 0;          // write a full checkpoint copy every n sweeps (pilot data)
  std::string snapshot_dir;
  bool snapshot_gzip = true;
  std::string stop_file;               // presence of this file stops the run at the next sweep
  double wall_budget_s = 0;            // stop after this many seconds (0: no limit)
  bool verbose = true;

  static RunConfig from_json(const ojson& j);
};

struct RunResult {
  int64_t sweeps_done = 0, final_sweep = 0;
  bool stopped_early = false;
  bool audits_ok = true;
  std::string status;
};

RunResult run_chain(const RunConfig& cfg);

}  // namespace cdt
