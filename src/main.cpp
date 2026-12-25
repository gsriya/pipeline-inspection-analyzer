// pia run  [--seed N] [--out DIR]   analyse one synthetic inspection run
// pia eval [--runs N]               score detection and sizing against truth
#include "pia/pia.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>

using namespace pia;

static bool hits(const Feature& f, const Defect& d, int ns) {
    if (std::fabs(d.x_mm - f.x_mm) > f.len_mm / 2 + 20) return false;
    double ds = std::fabs(std::fmod(d.s_pos - f.s_centre + 1.5 * ns, ns) - 0.5 * ns);
    return ds <= f.width_s / 2.0 + 2;
}

struct Score { int truth = 0, found = 0, deep = 0, deep_found = 0, features = 0, false_calls = 0;
               int welds = 0, welds_found = 0, sized = 0, within10 = 0, spikes = 0;
               int critical = 0, critical_repair = 0, repair = 0, schedule = 0;
               double depth_abs = 0, len_abs = 0, ms = 0, mcells = 0; };

static Score run_once(uint32_t seed, const Calibration& cal, double tol, std::vector<Anomaly>* keep, std::vector<double>* welds_out) {
    PipeSpec p; ScanSpec sc; Truth t; Score sc_;
    Grid g = simulate(p, sc, seed, t);
    auto t0 = std::chrono::steady_clock::now();
    normalise(g);
    auto welds = find_welds(g, sc.dx_mm);
    auto fs = find_features(g, welds, sc.dx_mm);
    size_features(fs, p, sc, cal);
    auto as = interact(fs, p, sc);
    assess(as, p, welds, sc.sensors, tol);
    sc_.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    sc_.mcells = g.v.size() / 1e6;

    sc_.truth = t.defects.size(); sc_.features = fs.size(); sc_.spikes = t.spikes;
    sc_.welds = t.welds_mm.size();
    for (double w : t.welds_mm)
        for (double f : welds) if (std::fabs(w - f) < 15) { sc_.welds_found++; break; }
    for (auto& d : t.defects) {
        int n = 0; const Feature* only = nullptr;
        for (auto& f : fs) if (hits(f, d, sc.sensors)) { n++; only = &f; }
        if (d.depth >= 0.4) sc_.deep++;
        if (n) { sc_.found++; if (d.depth >= 0.4) sc_.deep_found++; }
        int shared = 0;
        if (only) for (auto& o : t.defects) if (hits(*only, o, sc.sensors)) shared++;
        if (n == 1 && shared == 1) {          // one-to-one: compare sizes
            double e = std::fabs(only->depth - d.depth);
            sc_.sized++; sc_.depth_abs += e; sc_.within10 += e <= 0.10;
            sc_.len_abs += std::fabs(only->len_mm - d.len_mm);
        }
    }
    for (auto& f : fs) {
        bool any = false;
        for (auto& d : t.defects) any |= hits(f, d, sc.sensors);
        sc_.false_calls += !any;
    }
    for (auto& a : as) { sc_.repair += a.action == "REPAIR"; sc_.schedule += a.action == "SCHEDULE"; }
    for (auto& d : t.defects) {            // did every truly >=80% deep flaw get a REPAIR call?
        if (d.depth < 0.8) continue;
        sc_.critical++;
        for (auto& a : as)
            if (std::fabs(d.x_mm - a.x_mm) <= a.len_mm / 2 + 20 && a.action == "REPAIR") { sc_.critical_repair++; break; }
    }
    if (keep) *keep = as;
    if (welds_out) *welds_out = welds;
    return sc_;
}

int main(int argc, char** argv) {
    std::string cmd = argc > 1 ? argv[1] : "run", out = "results";
    uint32_t seed = 1; int runs = 5; double tol = 0.10;
    for (int k = 2; k + 1 < argc; k += 2) {
        if (!std::strcmp(argv[k], "--seed")) seed = std::stoul(argv[k + 1]);
        else if (!std::strcmp(argv[k], "--out")) out = argv[k + 1];
        else if (!std::strcmp(argv[k], "--runs")) runs = std::stoi(argv[k + 1]);
        else if (!std::strcmp(argv[k], "--tol")) tol = std::stod(argv[k + 1]);
    }
    PipeSpec p; ScanSpec sc;
    Calibration cal = calibrate(p, sc, 99);   // calibration spool, never scored

    if (cmd == "run") {
        std::vector<Anomaly> as; std::vector<double> welds;
        Score s = run_once(seed, cal, tol, &as, &welds);
        std::filesystem::create_directories(out);
        FILE* f = std::fopen((out + "/anomalies.csv").c_str(), "w");
        std::fprintf(f, "id,chainage_m,joint,from_weld_m,clock,depth_pct,assessed_depth_pct,length_mm,width_mm,members,pf_b31g_mpa,pf_mod_b31g_mpa,erf,action\n");
        int id = 1, repair = 0, sched = 0;
        for (auto& a : as) {
            std::fprintf(f, "%d,%.2f,%d,%.2f,%s,%.0f,%.0f,%.0f,%.0f,%d,%.2f,%.2f,%.3f,%s\n", id++, a.x_mm / 1000, a.joint, a.from_weld_m,
                         a.clock.c_str(), a.depth * 100, a.assessed_depth * 100, a.len_mm, a.wid_mm, a.members, a.pf_b31g, a.pf_mod, a.erf, a.action.c_str());
            repair += a.action == "REPAIR"; sched += a.action == "SCHEDULE";
        }
        std::fclose(f);
        std::printf("Run %u: %.0f m, %zu welds, %zu anomalies (%d REPAIR, %d SCHEDULE) in %.0f ms\n",
                    seed, sc.length_m, welds.size(), as.size(), repair, sched, s.ms);
        std::printf("Wrote %s/anomalies.csv\n", out.c_str());
        return 0;
    }

    auto total = [&](double t) {
        Score tot;
        for (int r = 1; r <= runs; ++r) {
            Score s = run_once(r, cal, t, nullptr, nullptr);
            tot.truth += s.truth; tot.found += s.found; tot.deep += s.deep; tot.deep_found += s.deep_found;
            tot.features += s.features; tot.false_calls += s.false_calls; tot.welds += s.welds;
            tot.welds_found += s.welds_found; tot.sized += s.sized; tot.within10 += s.within10;
            tot.depth_abs += s.depth_abs; tot.len_abs += s.len_abs; tot.ms += s.ms; tot.mcells += s.mcells;
            tot.spikes += s.spikes; tot.critical += s.critical; tot.critical_repair += s.critical_repair;
            tot.repair += s.repair; tot.schedule += s.schedule;
        }
        return tot;
    };
    Score raw = total(0.0), tot = total(tol);
    char js[2048];
    std::snprintf(js, sizeof js,
        "{\n  \"runs\": %d,\n  \"defects\": %d,\n  \"detected\": %d,\n  \"detected_depth_ge_40pct\": \"%d/%d\",\n"
        "  \"false_calls\": %d,\n  \"spikes_injected\": %d,\n  \"welds_found\": \"%d/%d\",\n"
        "  \"depth_within_10pct_wt\": %.3f,\n  \"depth_mae_pct_wt\": %.1f,\n  \"length_mae_mm\": %.1f,\n"
        "  \"no_tolerance\": {\"critical_flaws_called_repair\": \"%d/%d\", \"repair\": %d, \"schedule\": %d},\n"
        "  \"tolerance_%.0fpct\": {\"critical_flaws_called_repair\": \"%d/%d\", \"repair\": %d, \"schedule\": %d},\n"
        "  \"avg_ms_per_600m_run\": %.0f,\n  \"million_samples_per_s\": %.0f\n}\n",
        runs, tot.truth, tot.found, tot.deep_found, tot.deep, tot.false_calls, tot.spikes, tot.welds_found, tot.welds,
        (double)tot.within10 / tot.sized, 100 * tot.depth_abs / tot.sized, tot.len_abs / tot.sized,
        raw.critical_repair, raw.critical, raw.repair, raw.schedule,
        tol * 100, tot.critical_repair, tot.critical, tot.repair, tot.schedule,
        tot.ms / runs, tot.mcells / (tot.ms / 1000));
    std::fputs(js, stdout);
    std::filesystem::create_directories("docs");
    FILE* f = std::fopen("docs/results.json", "w"); std::fputs(js, f); std::fclose(f);
    return 0;
}
