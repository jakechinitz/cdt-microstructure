#include "checkpoint.hpp"

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

#include <zlib.h>

#include <charconv>
#include <cmath>
#include <system_error>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace cdt {

namespace {

bool ends_with(const std::string& s, const std::string& suf) {
  return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

inline double pymod1(double x) {
  double m = std::fmod(x, 1.0);
  if (m != 0.0) {
    if (m < 0) m += 1.0;
  } else {
    m = 0.0;
  }
  return m;
}

void put_u64(std::string& out, uint64_t x) {
  char buf[24];
  auto r = std::to_chars(buf, buf + sizeof buf, x);
  out.append(buf, r.ptr);
}
void put_i64(std::string& out, int64_t x) {
  char buf[24];
  auto r = std::to_chars(buf, buf + sizeof buf, x);
  out.append(buf, r.ptr);
}
void put_double(std::string& out, double x) {
  char buf[40];
  auto r = std::to_chars(buf, buf + sizeof buf, x);  // shortest round-trip form
  std::string s(buf, r.ptr);
  // keep it a JSON float (Python json writes 0.5, 1e-05, 0.0)
  if (s.find_first_of(".eEn") == std::string::npos) s += ".0";
  out += s;
}

}  // namespace

std::string read_text(const std::string& path) {
  if (ends_with(path, ".gz")) {
    gzFile f = gzopen(path.c_str(), "rb");
    if (!f) throw std::runtime_error("cannot open " + path);
    std::string out;
    char buf[1 << 16];
    int n;
    while ((n = gzread(f, buf, sizeof buf)) > 0) out.append(buf, n);
    gzclose(f);
    if (n < 0) throw std::runtime_error("gzip read error in " + path);
    return out;
  }
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

void write_text_atomic(const std::string& path, const std::string& text) {
  const std::string tmp = path + ".tmp";
  if (ends_with(path, ".gz")) {
    gzFile f = gzopen(tmp.c_str(), "wb6");
    if (!f) throw std::runtime_error("cannot write " + tmp);
    size_t off = 0;
    while (off < text.size()) {
      const unsigned chunk = static_cast<unsigned>(std::min<size_t>(text.size() - off, 1u << 24));
      if (gzwrite(f, text.data() + off, chunk) != (int)chunk) throw std::runtime_error("gzip write error");
      off += chunk;
    }
    gzclose(f);
  } else {
    FILE* f = std::fopen(tmp.c_str(), "wb");
    if (!f) throw std::runtime_error("cannot write " + tmp);
    if (std::fwrite(text.data(), 1, text.size(), f) != text.size()) throw std::runtime_error("write error");
    std::fflush(f);
    std::fclose(f);
  }
#ifdef _WIN32
  // Windows: rename() refuses an existing target, so replace it explicitly (atomic on NTFS).
  // A reader (monitoring, antivirus, sync) can hold the target briefly: retry for up to ~30 s.
  bool moved = false;
  for (int attempt = 0; attempt < 300 && !moved; ++attempt) {
    moved = MoveFileExA(tmp.c_str(), path.c_str(), MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH) != 0;
    if (!moved) Sleep(100);
  }
  if (!moved) throw std::runtime_error("rename failed for " + path);
#else
  if (std::rename(tmp.c_str(), path.c_str()) != 0) throw std::runtime_error("rename failed for " + path);
#endif
}

namespace {

// Minimal order-preserving scanner for the large, regular objects of a checkpoint
// (vtime, pent, nbr). meta and extra are handed to nlohmann::json.
struct Scanner {
  const char* p;
  const char* end;
  void ws() {
    while (p < end && (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t')) ++p;
  }
  [[noreturn]] void fail(const char* what) { throw std::runtime_error(std::string("checkpoint parse error: ") + what); }
  void expect(char c) {
    ws();
    if (p >= end || *p != c) fail("unexpected character");
    ++p;
  }
  bool peek(char c) {
    ws();
    return p < end && *p == c;
  }
  std::string key() {
    expect('"');
    const char* s = p;
    while (p < end && *p != '"') {
      if (*p == '\\') fail("escaped key");
      ++p;
    }
    std::string k(s, p);
    ++p;
    return k;
  }
  int64_t integer() {
    ws();
    int64_t v = 0;
    auto r = std::from_chars(p, end, v);
    if (r.ec != std::errc()) fail("integer");
    p = r.ptr;
    return v;
  }
  uint64_t uinteger() {
    ws();
    uint64_t v = 0;
    auto r = std::from_chars(p, end, v);
    if (r.ec != std::errc()) fail("unsigned integer");
    p = r.ptr;
    return v;
  }
  void skip_value() {
    ws();
    int depth = 0;
    bool in_str = false;
    while (p < end) {
      const char c = *p;
      if (in_str) {
        if (c == '\\') ++p;
        else if (c == '"') in_str = false;
        ++p;
        continue;
      }
      if (c == '"') in_str = true;
      else if (c == '{' || c == '[') ++depth;
      else if (c == '}' || c == ']') {
        if (depth == 0) return;
        --depth;
        if (depth == 0) { ++p; return; }
      } else if (c == ',' && depth == 0) return;
      ++p;
    }
  }
};

}  // namespace

void load_checkpoint(const std::string& path, Triangulation& T, json& meta, json& extra,
                     EngineState& eng) {
  const std::string text = read_text(path);
  Scanner sc{text.data(), text.data() + text.size()};
  std::vector<std::pair<uint64_t, int>> vtimes;
  std::vector<std::pair<uint64_t, std::array<uint64_t, 5>>> pents;
  std::vector<std::pair<uint64_t, std::array<int64_t, 5>>> nbrs;
  bool haveK = false;
  meta = json::object();
  extra = json();
  sc.expect('{');
  if (!sc.peek('}')) {
    for (;;) {
      const std::string k = sc.key();
      sc.expect(':');
      if (k == "K") {
        T.K = static_cast<int>(sc.integer());
        haveK = true;
      } else if (k == "vtime" || k == "pent" || k == "nbr") {
        sc.expect('{');
        if (!sc.peek('}')) {
          for (;;) {
            const uint64_t id = std::stoull(sc.key());
            sc.expect(':');
            if (k == "vtime") {
              vtimes.emplace_back(id, static_cast<int>(sc.integer()));
            } else {
              sc.expect('[');
              if (k == "pent") {
                std::array<uint64_t, 5> a;
                for (int i = 0; i < 5; ++i) { if (i) sc.expect(','); a[i] = sc.uinteger(); }
                pents.emplace_back(id, a);
              } else {
                std::array<int64_t, 5> a;
                for (int i = 0; i < 5; ++i) { if (i) sc.expect(','); a[i] = sc.integer(); }
                nbrs.emplace_back(id, a);
              }
              sc.expect(']');
            }
            if (sc.peek(',')) { ++sc.p; continue; }
            break;
          }
        }
        sc.expect('}');
      } else if (k == "next_pid") {
        T.next_pid = sc.uinteger();
      } else if (k == "next_vid") {
        T.next_vid = sc.uinteger();
      } else {
        sc.ws();
        const char* s = sc.p;
        sc.skip_value();
        json v = json::parse(std::string(s, sc.p));
        if (k == "meta") meta = v.is_null() ? json::object() : v;
        else if (k == "extra") extra = v;
      }
      if (sc.peek(',')) { ++sc.p; continue; }
      break;
    }
  }
  sc.expect('}');
  if (!haveK) throw std::runtime_error("checkpoint has no K");

  std::unordered_map<uint64_t, int32_t> vslot, pslot;
  vslot.reserve(vtimes.size() * 2);
  for (auto& [key, t] : vtimes) vslot[key] = T.new_vertex_with_key(t, key);
  pslot.reserve(pents.size() * 2);
  for (auto& [key, a] : pents) {
    int32_t s[5];
    for (int i = 0; i < 5; ++i) {
      auto it = vslot.find(a[i]);
      if (it == vslot.end()) throw std::runtime_error("pentachoron references an unknown vertex");
      s[i] = it->second;
    }
    pslot[key] = T.add_pentachoron_with_key(s, key);
  }
  for (auto& [key, a] : nbrs) {
    const int32_t p = pslot.at(key);
    for (int i = 0; i < 5; ++i) {
      if (a[i] < 0) { T.pn[p][i] = -1; continue; }
      auto it = pslot.find(static_cast<uint64_t>(a[i]));
      T.pn[p][i] = (it == pslot.end()) ? -1 : it->second;
    }
  }
  eng = EngineState{};
  if (extra.is_object()) {
    if (extra.contains("kind") && extra["kind"] == "t3_winding_markers_v1") {
      T.markers_on = true;
      T.marker_side = extra.value("side", 0);
      for (auto& [k, x] : extra["theta"].items()) {
        auto it = vslot.find(std::stoull(k));
        if (it == vslot.end()) continue;
        const int32_t v = it->second;
        for (int a = 0; a < 3; ++a) T.theta[v][a] = pymod1(x[a].get<double>());
        T.has_theta[v] = 1;
      }
      T.assignment_failures = extra.value("assignment_failures", 0);
      T.minimum_resultant = extra.value("minimum_resultant", 1.0);
      if (extra.contains("uncertain_vertices"))
        for (auto& u : extra["uncertain_vertices"]) {
          auto it = vslot.find(u.get<uint64_t>());
          if (it != vslot.end()) T.uncertain[it->second] = 1;
        }
      T.ambiguous_assignments = extra.value("ambiguous_assignments", 0);
    }
    if (extra.contains("cdt4_engine")) {
      const auto& e = extra["cdt4_engine"];
      eng.sweep = e.value("sweep", 0);
      if (e.contains("rng_state")) {
        eng.has_rng = true;
        eng.rng_state = e["rng_state"].get<std::string>();
      }
      if (e.contains("vert_bag_order")) {
        std::vector<int32_t> order;
        for (auto& k : e["vert_bag_order"]) order.push_back(vslot.at(k.get<uint64_t>()));
        if (order.size() != T.vert_bag.size()) throw std::runtime_error("vert_bag_order size mismatch");
        for (int32_t v : T.vert_bag.items) T.vbagpos[v] = -1;
        T.vert_bag.items.clear();
        for (int32_t v : order) T.vert_bag.add(v);
        if (T.vert_bag.size() != order.size()) throw std::runtime_error("vert_bag_order has duplicates");
      }
    } else if (extra.contains("production_tt_v1")) {
      eng.sweep = extra["production_tt_v1"].value("global_sweep", 0);
    }
  }
}

void save_checkpoint(const std::string& path, const Triangulation& T, const json& meta, json extra,
                     const EngineState& eng) {
  // engine and marker state into extra
  if (!extra.is_object()) extra = json::object();
  if (!T.markers_on && extra.contains("kind") && extra["kind"] == "t3_winding_markers_v1") {
    // markers were not carried by this run: never pass stale marker values on
    for (const char* k : {"kind", "theta", "uncertain_vertices", "assignment_failures", "minimum_resultant",
                          "ambiguous_assignments"})
      extra.erase(k);
    extra["markers_dropped"] = "cdt4 ran with markers off; the input marker state is no longer valid";
  }
  if (T.markers_on) {
    extra["kind"] = "t3_winding_markers_v1";
    extra["side"] = T.marker_side;
    json th = json::object();
    for (int32_t v : T.vert_bag.items)
      if (T.has_theta[v]) th[std::to_string(T.vkey[v])] = {T.theta[v][0], T.theta[v][1], T.theta[v][2]};
    extra["theta"] = std::move(th);
    extra["assignment_failures"] = T.assignment_failures;
    extra["minimum_resultant"] = T.minimum_resultant;
    std::vector<uint64_t> unc;
    for (int32_t v : T.vert_bag.items)
      if (T.uncertain[v] && T.has_theta[v]) unc.push_back(T.vkey[v]);
    std::sort(unc.begin(), unc.end());
    extra["uncertain_vertices"] = unc;
    extra["ambiguous_assignments"] = T.ambiguous_assignments;
  }
  json e = json::object();
  e["version"] = "cdt4 1.0";
  e["sweep"] = eng.sweep;
  if (eng.has_rng) e["rng_state"] = eng.rng_state;
  std::vector<uint64_t> order;
  order.reserve(T.vert_bag.size());
  for (int32_t v : T.vert_bag.items) order.push_back(T.vkey[v]);
  e["vert_bag_order"] = std::move(order);
  extra["cdt4_engine"] = std::move(e);

  std::string out;
  out.reserve(static_cast<size_t>(T.N4()) * 120 + 1024);
  out += "{\"K\": ";
  put_i64(out, T.K);
  out += ", \"vtime\": {";
  bool first = true;
  auto vt = [&](int32_t v) {
    if (!first) out += ", ";
    first = false;
    out += '"';
    put_u64(out, T.vkey[v]);
    out += "\": ";
    put_i64(out, T.vtime[v]);
  };
  for (int32_t v : T.vert_bag.items) vt(v);
  for (size_t v = 0; v < T.valloc.size(); ++v)
    if (T.valloc[v] && T.vbagpos[v] < 0) vt(static_cast<int32_t>(v));
  out += "}, \"pent\": {";
  first = true;
  for (int32_t p : T.pent_bag.items) {
    if (!first) out += ", ";
    first = false;
    out += '"';
    put_u64(out, T.pkey[p]);
    out += "\": [";
    for (int i = 0; i < 5; ++i) {
      if (i) out += ", ";
      put_u64(out, T.vkey[T.pv[p][i]]);
    }
    out += ']';
  }
  out += "}, \"nbr\": {";
  first = true;
  for (int32_t p : T.pent_bag.items) {
    if (!first) out += ", ";
    first = false;
    out += '"';
    put_u64(out, T.pkey[p]);
    out += "\": [";
    for (int i = 0; i < 5; ++i) {
      if (i) out += ", ";
      const int32_t q = T.pn[p][i];
      if (q < 0 || !T.alive(q)) out += "-1";
      else put_u64(out, T.pkey[q]);
    }
    out += ']';
  }
  out += "}, \"next_pid\": ";
  put_u64(out, T.next_pid);
  out += ", \"next_vid\": ";
  put_u64(out, T.next_vid);
  out += ", \"meta\": ";
  out += meta.dump();
  out += ", \"extra\": ";
  out += extra.dump();
  out += "}";
  write_text_atomic(path, out);
  (void)put_double;
}

}  // namespace cdt
