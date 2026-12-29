#include "run.hpp"

#include <csignal>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

#include "checks.hpp"

namespace cdt {

namespace {

volatile std::sig_atomic_t g_stop = 0;
void on_signal(int) { g_stop = 1; }

template <class T>
void get_opt(const ojson& j, const char* k, T& v) {
  if (j.contains(k) && !j[k].is_null()) v = j[k].get<T>();
}

double action(const Triangulation& T, const RunConfig& c) {
  const double N0 = static_cast<double>(T.N0());
  double S = -(c.k0 + 6 * c.Delta) * N0 + c.k4 * static_cast<double>(T.n41 + T.n32) +
             c.Delta * static_cast<double>(T.n41);
  const int64_t d = T.n41 - c.target_N41;
  return S + c.eps * static_cast<double>(d * d);
}

std::string now_iso() {
  std::time_t t = std::time(nullptr);
  char buf[32];
  std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%SZ", std::gmtime(&t));
  return buf;
}

void truncate_csv(const std::string& path, int64_t keep_upto, const std::string& header) {
  std::vector<std::string> kept;
  bool have_header = false;
  {
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty()) continue;
      if (!have_header) {
        have_header = true;
        kept.push_back(line);
        continue;
      }
      const int64_t s = std::stoll(line.substr(0, line.find(',')));
      if (s <= keep_upto) kept.push_back(line);
    }
  }
  std::ofstream out(path, std::ios::trunc);
  if (!have_header) out << header << "\n";
  for (auto& l : kept) out << l << "\n";
}

}  // namespace

RunConfig RunConfig::from_json(const ojson& j) {
  RunConfig c;
  const ojson& cp = j.contains("couplings") ? j["couplings"] : j;
  get_opt(cp, "k0", c.k0);
  get_opt(cp, "Delta", c.Delta);
  get_opt(cp, "k4", c.k4);
  get_opt(cp, "eps", c.eps);
  get_opt(cp, "beta", c.beta);
  get_opt(cp, "target_N41", c.target_N41);
  for (const char* k : {"k0", "Delta", "k4", "eps", "target_N41"})
    if (!cp.contains(k) || cp[k].is_null())
      throw std::runtime_error(std::string("missing coupling: ") + k);
  get_opt(j, "strictness", c.strictness);
  get_opt(j, "causal", c.causal);
  get_opt(j, "markers", c.markers);
  get_opt(j, "mode", c.mode);
  if (c.mode != "fast" && c.mode != "reference") throw std::runtime_error("mode must be fast or reference");
  get_opt(j, "input", c.input);
  get_opt(j, "output", c.output);
  get_opt(j, "seed", c.seed);
  get_opt(j, "reseed", c.reseed);
  get_opt(j, "sweeps", c.sweeps);
  get_opt(j, "to_sweep", c.to_sweep);
  get_opt(j, "checkpoint_every", c.checkpoint_every);
  get_opt(j, "audit_every", c.audit_every);
  get_opt(j, "links_every", c.links_every);
  get_opt(j, "diag_every", c.diag_every);
  get_opt(j, "final_full_audit", c.final_full_audit);
  get_opt(j, "volume_csv", c.volume_csv);
  get_opt(j, "log", c.log_path);
  get_opt(j, "snapshot_every", c.snapshot_every);
  get_opt(j, "snapshot_dir", c.snapshot_dir);
  get_opt(j, "snapshot_gzip", c.snapshot_gzip);
  get_opt(j, "stop_file", c.stop_file);
  get_opt(j, "wall_budget_s", c.wall_budget_s);
  get_opt(j, "verbose", c.verbose);
  if (c.input.empty() || c.output.empty()) throw std::runtime_error("input and output are required");
  return c;
}

RunResult run_chain(const RunConfig& cfg) {
  std::signal(SIGTERM, on_signal);
  std::signal(SIGINT, on_signal);
  Triangulation T;
  json meta, extra;
  EngineState eng;
  load_checkpoint(cfg.input, T, meta, extra, eng);
  if (cfg.markers == "off") T.markers_on = false;
  if (cfg.markers == "on" && !T.markers_on)
    throw std::runtime_error("markers requested but the input carries no t3 marker state");

  Rng rng(cfg.seed);
  if (eng.has_rng && !cfg.reseed) rng.set_state_hex(eng.rng_state);
  const int64_t start_sweep = eng.sweep;
  int64_t target = cfg.to_sweep >= 0 ? cfg.to_sweep : start_sweep + cfg.sweeps;
  RunResult res;
  res.final_sweep = start_sweep;

  const std::string header = "sweep,N4,N41,N32,N0,pin_residual,max_vertex_order,unix_time";
  FILE* vol = nullptr;
  if (!cfg.volume_csv.empty()) {
    if (std::filesystem::exists(cfg.volume_csv)) truncate_csv(cfg.volume_csv, start_sweep, header);
    else { std::ofstream(cfg.volume_csv) << header << "\n"; }
    vol = std::fopen(cfg.volume_csv.c_str(), "a");
  }
  std::ofstream logf;
  if (!cfg.log_path.empty()) logf.open(cfg.log_path, std::ios::app);
  auto log = [&](const ojson& j) {
    if (logf) logf << j.dump() << "\n" << std::flush;
    if (cfg.verbose) std::cout << j.dump() << std::endl;
  };
  if (!cfg.snapshot_dir.empty()) std::filesystem::create_directories(cfg.snapshot_dir);

  ojson cpl = {{"k0", cfg.k0}, {"Delta", cfg.Delta}, {"k4", cfg.k4}, {"eps", cfg.eps},
               {"beta", cfg.beta}, {"target_N41", cfg.target_N41}, {"K", T.K}};
  log({{"event", "start"}, {"time", now_iso()}, {"input", cfg.input}, {"start_sweep", start_sweep},
       {"target_sweep", target}, {"couplings", cpl}, {"N4", T.N4()}, {"N41", T.n41}, {"N32", T.n32},
       {"N0", T.N0()}, {"markers", T.markers_on}, {"mode", cfg.mode}, {"rng", eng.has_rng && !cfg.reseed ? "restored" : "seeded"}});

  auto save = [&](const std::string& path) {
    EngineState e;
    e.sweep = eng.sweep;
    e.has_rng = true;
    e.rng_state = rng.state_hex();
    json m = meta;
    m["sweep"] = eng.sweep;
    m["engine"] = "cdt4";
    m["couplings"] = json::parse(cpl.dump());
    save_checkpoint(path, T, m, extra, e);
  };

  double S = action(T, cfg);
  const bool fast = (cfg.mode == "fast");
  auto action_delta = [&](int64_t dN0, int64_t dN41, int64_t dN32) {
    const double S_cur = action(T, cfg);
    const double N0 = static_cast<double>(T.N0() + dN0);
    const int64_t n41 = T.n41 + dN41, n32 = T.n32 + dN32;
    const int64_t d = n41 - cfg.target_N41;
    const double S_new = -(cfg.k0 + 6 * cfg.Delta) * N0 + cfg.k4 * static_cast<double>(n41 + n32) +
                         cfg.Delta * static_cast<double>(n41) + cfg.eps * static_cast<double>(d * d);
    return S_new - S_cur;
  };
  int64_t prop[7] = {0}, ok_n[7] = {0}, acc[7] = {0};
  auto t_start = std::chrono::steady_clock::now();
  auto t_block = t_start;
  int64_t block_sweeps = 0;
  res.status = "complete";
  while (eng.sweep < target) {
    const int64_t attempts = std::max<int64_t>(1, T.N4());
    if (fast) {
      for (int64_t a = 0; a < attempts; ++a) {
        Move mt;
        const int r = T.propose_fast(rng, cfg.strictness, cfg.causal, cfg.beta, action_delta, mt);
        ++prop[(int)mt];
        if (r >= 1) ++ok_n[(int)mt];
        if (r == 2) ++acc[(int)mt];
      }
      S = action(T, cfg);
    } else {
      for (int64_t a = 0; a < attempts; ++a) {
        const int64_t N4b = T.N4(), N0b = T.N0();
        Move mt;
        Undo undo;
        const bool ok = T.propose_and_apply(rng, cfg.strictness, cfg.causal, mt, undo);
        ++prop[(int)mt];
        if (!ok) continue;
        ++ok_n[(int)mt];
        const double S_new = action(T, cfg);
        const double H = hastings_log(mt, N4b, N0b);
        if (rng.random() < std::exp(std::min(50.0, -cfg.beta * (S_new - S) + H))) {
          S = S_new;
          ++acc[(int)mt];
        } else {
          if (!T.apply_undo(undo)) throw std::logic_error("undo of a rejected move failed");
          if (T.N4() != N4b) throw std::logic_error("undo did not restore N4");
        }
      }
    }
    T.marker_update();
    S = action(T, cfg);
    ++eng.sweep;
    ++block_sweeps;
    if (vol) {
      std::fprintf(vol, "%lld,%lld,%lld,%lld,%lld,%lld,%d,%lld\n", (long long)eng.sweep, (long long)T.N4(),
                   (long long)T.n41, (long long)T.n32, (long long)T.N0(),
                   (long long)(T.n41 - cfg.target_N41), T.max_vertex_order(), (long long)std::time(nullptr));
      std::fflush(vol);
    }
    const bool last = (eng.sweep >= target);
    const bool stop_req = g_stop || (!cfg.stop_file.empty() && std::filesystem::exists(cfg.stop_file)) ||
                          (cfg.wall_budget_s > 0 &&
                           std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() >
                               cfg.wall_budget_s);
    const bool do_ckpt = last || stop_req || (cfg.checkpoint_every > 0 && eng.sweep % cfg.checkpoint_every == 0);
    const bool do_audit = (cfg.audit_every > 0 && eng.sweep % cfg.audit_every == 0) || last || stop_req;
    const bool do_links = (cfg.links_every > 0 && eng.sweep % cfg.links_every == 0) ||
                          (last && cfg.final_full_audit);
    if (do_audit || do_links) {
      const auto t0 = std::chrono::steady_clock::now();
      VerifyReport vr = verify(T, do_links);
      FoliationReport fr = causal_slice_report(T);
      const bool good = vr.ok && fr.bad_triangles == 0 && fr.same_side == 0;
      ojson j = {{"event", "audit"}, {"sweep", eng.sweep}, {"ok", good}, {"verify_ok", vr.ok},
                 {"gluing_ok", vr.ok_gluing_only}, {"simplicial", vr.gluing.is_simplicial},
                 {"euler_char", vr.euler_char}, {"running_counts_match", vr.running_counts_match},
                 {"links_checked", vr.links_checked}, {"link_failures", vr.link_failures},
                 {"foliation_bad_triangles", fr.bad_triangles}, {"same_side_tetrahedra", fr.same_side},
                 {"seconds", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()}};
      log(j);
      if (!good) {
        res.audits_ok = false;
        res.status = "audit_failed";
        save(cfg.output + ".audit_failed.json");
        break;
      }
    }
    if (cfg.diag_every > 0 && eng.sweep % cfg.diag_every == 0) {
      const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_block).count();
      ojson pr = ojson::object(), ac = ojson::object();
      for (int m = 0; m < 7; ++m) {
        pr[kMoveNames[m]] = prop[m];
        ac[kMoveNames[m]] = {ok_n[m], acc[m]};
      }
      log({{"event", "diag"}, {"sweep", eng.sweep}, {"N4", T.N4()}, {"N41", T.n41}, {"N32", T.n32},
           {"N0", T.N0()}, {"pin_residual", T.n41 - cfg.target_N41}, {"profile", volume_profile(T)},
           {"d_H", hausdorff_dim(T, 1000003ULL * (uint64_t)eng.sweep + 7)},
           {"max_vertex_order", T.max_vertex_order()},
           {"seconds_per_sweep", block_sweeps ? secs / block_sweeps : 0.0},
           {"proposals", pr}, {fast ? "valid_site_accepted" : "valid_after_filters_accepted", ac},
           {"marker_failures", T.assignment_failures}, {"ambiguous_markers", T.ambiguous_assignments}});
      t_block = std::chrono::steady_clock::now();
      block_sweeps = 0;
    }
    if (cfg.snapshot_every > 0 && eng.sweep % cfg.snapshot_every == 0 && !cfg.snapshot_dir.empty()) {
      char name[64];
      std::snprintf(name, sizeof name, "snapshot_%08lld.json%s", (long long)eng.sweep,
                    cfg.snapshot_gzip ? ".gz" : "");
      save((std::filesystem::path(cfg.snapshot_dir) / name).string());
    }
    if (do_ckpt) save(cfg.output);
    if (stop_req && !last) {
      res.stopped_early = true;
      res.status = "paused";
      break;
    }
  }
  if (vol) std::fclose(vol);
  res.final_sweep = eng.sweep;
  res.sweeps_done = eng.sweep - start_sweep;
  log({{"event", "end"}, {"time", now_iso()}, {"status", res.status}, {"sweep", eng.sweep},
       {"seconds", std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count()},
       {"N4", T.N4()}, {"N41", T.n41}, {"N32", T.n32}, {"N0", T.N0()}});
  return res;
}

}  // namespace cdt
