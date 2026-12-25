#include "pia/pia.hpp"
#include <cmath>
#include <cstdio>

using namespace pia;
static int fails = 0, passes = 0;
#define CHECK(c) do { if (c) passes++; else { fails++; std::printf("FAIL line %d: %s\n", __LINE__, #c); } } while (0)

static Grid blank(int nx, int ns) { Grid g; g.nx = nx; g.ns = ns; g.v.assign((size_t)nx * ns, 0.f); return g; }

int main() {
    PipeSpec p;
    // Burst pressure formulas
    double intact = 2 * (p.smys_mpa + 69) * p.wt_mm / p.od_mm;
    CHECK(std::fabs(burst_mod_b31g(0, 100, p) - intact) < 1e-9);
    CHECK(burst_mod_b31g(0.6, 100, p) < burst_mod_b31g(0.3, 100, p));      // deeper is weaker
    CHECK(burst_mod_b31g(0.5, 400, p) < burst_mod_b31g(0.5, 50, p));       // longer is weaker
    double z50 = std::sqrt(50 * p.od_mm * p.wt_mm);                        // Folias branches meet
    CHECK(std::fabs(burst_mod_b31g(0.5, z50 - 1e-6, p) / burst_mod_b31g(0.5, z50 + 1e-6, p) - 1) < 0.005);
    double longL = 1000;                                                   // z > 20 in original B31G
    CHECK(std::fabs(burst_b31g(0.5, longL, p) - 2 * 1.1 * p.smys_mpa * 0.5 * p.wt_mm / p.od_mm) < 1e-9);
    CHECK(burst_mod_b31g(0.5, 100, p) > burst_b31g(0.5, 100, p));          // modified is less conservative

    // Detection: a flaw across sensor 15 -> 0 is one feature (pipe wraps round)
    Grid g = blank(40, 16);
    for (int i = 10; i < 14; ++i) { g.at(i, 15) = 0.3f; g.at(i, 0) = 0.3f; }
    g.at(30, 5) = 0.5f;                                                    // single-sample spike
    auto fs = find_features(g, {}, 5.0);
    CHECK(fs.size() == 1);
    CHECK(fs.size() == 1 && fs[0].width_s == 2 && fs[0].s0 == 15);

    // Welds: a full ring is a weld, and is not reported as metal loss
    Grid w = blank(60, 16);
    for (int s = 0; s < 16; ++s) { w.at(29, s) = 0.8f; w.at(30, s) = 0.8f; }
    auto welds = find_welds(w, 5.0);
    CHECK(welds.size() == 1 && std::fabs(welds[0] - 147.5) < 1e-9);
    CHECK(find_features(w, welds, 5.0).empty());

    // Interaction: within 6t axially -> one flaw; far apart -> two
    ScanSpec sc;
    auto feat = [](double x, double L) { Feature f{}; f.x_mm = x; f.len_mm = L; f.s0 = 10; f.width_s = 3;
                                         f.wid_mm = 60; f.depth = 0.3; f.s_centre = 11.5; return f; };
    CHECK(interact({feat(1000, 50), feat(1080, 50)}, p, sc).size() == 1);  // 30 mm gap < 57 mm
    CHECK(interact({feat(1000, 50), feat(1200, 50)}, p, sc).size() == 2);
    auto merged = interact({feat(1000, 50), feat(1080, 50)}, p, sc);
    CHECK(std::fabs(merged[0].len_mm - 130) < 1e-9 && merged[0].members == 2);

    // Location and action
    CHECK(clock_position(0, 96) == "12:00");
    CHECK(clock_position(24, 96) == "3:00");
    CHECK(clock_position(48, 96) == "6:00");
    std::vector<Anomaly> as{{5000, 40, 40, 0.85, 0}, {20000, 40, 40, 0.15, 0}};
    assess(as, p, {12000.0}, 96, 0.0);
    CHECK(as[0].action == "REPAIR" && as[0].joint == 1);
    CHECK(as[1].action == "MONITOR" && as[1].joint == 2 && std::fabs(as[1].from_weld_m - 8.0) < 1e-9);

    std::vector<Anomaly> tol{{5000, 40, 40, 0.75, 0}};                    // 75% + 10% tolerance -> repair
    assess(tol, p, {}, 96, 0.10);
    CHECK(tol[0].action == "REPAIR" && std::fabs(tol[0].assessed_depth - 0.85) < 1e-9);

    std::printf("%d passed, %d failed\n", passes, fails);
    return fails ? 1 : 0;
}
