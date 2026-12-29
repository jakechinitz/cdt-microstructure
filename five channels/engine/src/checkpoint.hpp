// cdt4 -- checkpoint I/O in the v6 Python JSON format (readable by v6_run_lib.load_checkpoint).
//
//   {"K", "vtime": {vid: t}, "pent": {pid: [5 vids]}, "nbr": {pid: [5 pids]},
//    "next_pid", "next_vid", "meta": {...}, "extra": {...}}
//
// Pentachora are written in pent_bag order, so a reload rebuilds the same bag. The engine adds
// extra["cdt4_engine"] = {version, sweep, rng_state, vert_bag_order}; with it a reload continues
// the chain bit for bit. Files ending in .gz are read and written through zlib.
#pragma once

#include <nlohmann/json.hpp>
#include <string>

#include "rng.hpp"
#include "triangulation.hpp"

namespace cdt {

using ojson = nlohmann::ordered_json;
using json = nlohmann::json;  // meta/extra: large objects (theta) parse in O(n log n)

struct EngineState {
  int64_t sweep = 0;
  bool has_rng = false;
  std::string rng_state;
};

// Loads geometry, markers (if extra.kind == t3_winding_markers_v1) and engine state.
void load_checkpoint(const std::string& path, Triangulation& T, json& meta, json& extra,
                     EngineState& eng);
void save_checkpoint(const std::string& path, const Triangulation& T, const json& meta,
                     json extra, const EngineState& eng);
std::string read_text(const std::string& path);
void write_text_atomic(const std::string& path, const std::string& text);

}  // namespace cdt
