// Synthetic in-line inspection run. Not real Baker Hughes data: a simple
// MFL-like model so the whole pipeline can be tested against known truth.
#include "pia/pia.hpp"
#include <cmath>
#include <random>

namespace pia {

static double taper(double dist, double half, double t = 10.0) {
    double a = std::fabs(dist);
    if (a <= half) return 1.0;
    if (a >= half + t) return 0.0;
    return 0.5 * (1.0 + std::cos(M_PI * (a - half) / t));
}

Grid simulate(const PipeSpec& p, const ScanSpec& sc, uint32_t seed, Truth& truth) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> N(0, 1);
    std::uniform_real_distribution<double> U(0, 1);

    Grid g;
    g.nx = (int)(sc.length_m * 1000 / sc.dx_mm);
    g.ns = sc.sensors;
    g.v.assign((size_t)g.nx * g.ns, 0.f);
    double circ_mm = M_PI * p.od_mm, ds_mm = circ_mm / g.ns, len = sc.length_m * 1000;

    // girth welds: joints of 11.5-12.5 m
    truth = Truth{};
    for (double x = 11500 + U(rng) * 1000; x < len - 500; x += 11500 + U(rng) * 1000)
        truth.welds_mm.push_back(x);

    auto near_weld = [&](double x, double gap) {
        for (double w : truth.welds_mm) if (std::fabs(w - x) < gap) return true;
        return false;
    };

    // metal-loss defects, kept away from welds and from each other
    auto add = [&](double x, double s, double d, double L, double W) {
        truth.defects.push_back({x, s, d, L, W});
    };
    int tries = 0;
    while (truth.defects.size() < 36 && tries++ < 10000) {
        double x = 500 + U(rng) * (len - 1000);
        if (near_weld(x, 400)) continue;
        bool clash = false;
        for (auto& d : truth.defects) if (std::fabs(d.x_mm - x) < 800) clash = true;
        if (clash) continue;
        double s = U(rng) * g.ns;
        double d = 0.10 + U(rng) * 0.65;
        if (truth.defects.size() < 2) d = 0.82 + U(rng) * 0.06;   // two very deep ones
        double L = 15 * std::pow(200.0 / 15, U(rng));             // 15-200 mm
        double W = 15 * std::pow(150.0 / 15, U(rng));
        add(x, s, d, L, W);
        if (truth.defects.size() % 9 == 0) {                      // interacting neighbour
            double L2 = 20 + U(rng) * 40;
            add(x + L / 2 + 30 + L2 / 2, s, 0.2 + U(rng) * 0.3, L2, W * 0.8);
        }
    }

    std::vector<double> gain(g.ns);
    for (auto& k : gain) k = 1.0 + 0.03 * N(rng);

    for (int i = 0; i < g.nx; ++i)
        for (int s = 0; s < g.ns; ++s)
            g.at(i, s) = (float)(gain[s] * (1.0 + sc.noise * N(rng)));

    for (double w : truth.welds_mm) {
        int c = (int)(w / sc.dx_mm);
        for (int i = std::max(0, c - 4); i <= std::min(g.nx - 1, c + 4); ++i) {
            double a = 0.8 * taper((i - c) * sc.dx_mm, 2.5, 10.0);
            for (int s = 0; s < g.ns; ++s) g.at(i, s) += (float)(gain[s] * a);
        }
    }

    for (auto& d : truth.defects) {
        // short or narrow pits leak less flux, so give a smaller peak
        double amp = d.depth * (1 - std::exp(-d.len_mm / 15)) * (1 - std::exp(-d.wid_mm / 15));
        int i0 = (int)((d.x_mm - d.len_mm / 2 - 12) / sc.dx_mm), i1 = (int)((d.x_mm + d.len_mm / 2 + 12) / sc.dx_mm);
        int half_s = (int)((d.wid_mm / 2 + 12) / ds_mm) + 1;
        for (int i = std::max(0, i0); i <= std::min(g.nx - 1, i1); ++i) {
            double fa = taper(i * sc.dx_mm - d.x_mm, d.len_mm / 2);
            for (int k = -half_s; k <= half_s; ++k) {
                int s = ((int)std::floor(d.s_pos) + k + g.ns) % g.ns;
                double dc = (std::floor(d.s_pos) + k + 0.5 - d.s_pos) * ds_mm;
                g.at(i, s) += (float)(gain[s] * amp * fa * taper(dc, d.wid_mm / 2));
            }
        }
    }

    for (int k = 0; k < 200; ++k) {  // single-sample electronic spikes
        int i = (int)(U(rng) * g.nx), s = (int)(U(rng) * g.ns);
        g.at(i, s) += 0.3f;
        truth.spikes++;
    }
    return g;
}

} // namespace pia
