#include "pia/pia.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>

namespace pia {

// ASME B31G (original): parabolic area 2/3 dL, flow stress 1.1 SMYS.
double burst_b31g(double d, double L, const PipeSpec& p) {
    double z = L * L / (p.od_mm * p.wt_mm);
    double flow = 1.1 * p.smys_mpa, sf;
    if (z <= 20) {
        double M = std::sqrt(1 + 0.8 * z);
        sf = flow * (1 - 2.0 / 3 * d) / (1 - 2.0 / 3 * d / M);
    } else {
        sf = flow * (1 - d);
    }
    return 2 * sf * p.wt_mm / p.od_mm;
}

// Modified B31G (0.85 dL): flow stress SMYS + 69 MPa, three-term Folias factor.
double burst_mod_b31g(double d, double L, const PipeSpec& p) {
    double z = L * L / (p.od_mm * p.wt_mm);
    double M = z <= 50 ? std::sqrt(1 + 0.6275 * z - 0.003375 * z * z) : 0.032 * z + 3.3;
    double sf = (p.smys_mpa + 69) * (1 - 0.85 * d) / (1 - 0.85 * d / M);
    return 2 * sf * p.wt_mm / p.od_mm;
}

static int circ_gap(int a0, int aw, int b0, int bw, int ns) {
    // sensors between two arcs, the short way round (0 if they overlap)
    auto inside = [&](int s, int st, int w) { return ((s - st + ns) % ns) < w; };
    for (int k = 0; k < bw; ++k) if (inside((b0 + k) % ns, a0, aw)) return 0;
    int g1 = (b0 - (a0 + aw) % ns + ns) % ns, g2 = (a0 - (b0 + bw) % ns + ns) % ns;
    return std::min(g1, g2);
}

// Neighbouring metal loss within 6t axially and circumferentially is assessed
// as one larger flaw (a common interaction rule).
std::vector<Anomaly> interact(const std::vector<Feature>& f, const PipeSpec& p, const ScanSpec& sc) {
    int n = f.size();
    std::vector<int> par(n);
    std::iota(par.begin(), par.end(), 0);
    auto root = [&](int a) { while (par[a] != a) a = par[a] = par[par[a]]; return a; };
    double lim = 6 * p.wt_mm, ds = M_PI * p.od_mm / sc.sensors;
    for (int a = 0; a < n; ++a)
        for (int b = a + 1; b < n; ++b) {
            double ax = std::max(0.0, std::fabs(f[a].x_mm - f[b].x_mm) - (f[a].len_mm + f[b].len_mm) / 2);
            if (ax > lim) continue;
            if (circ_gap(f[a].s0, f[a].width_s, f[b].s0, f[b].width_s, sc.sensors) * ds > lim) continue;
            par[root(a)] = root(b);
        }
    std::vector<Anomaly> out;
    std::vector<int> slot(n, -1);
    for (int a = 0; a < n; ++a) {
        int r = root(a);
        double lo = f[a].x_mm - f[a].len_mm / 2, hi = f[a].x_mm + f[a].len_mm / 2;
        if (slot[r] < 0) {
            slot[r] = out.size();
            out.push_back({f[a].x_mm, f[a].len_mm, f[a].wid_mm, f[a].depth, f[a].s_centre});
            continue;
        }
        Anomaly& m = out[slot[r]];
        double mlo = std::min(m.x_mm - m.len_mm / 2, lo), mhi = std::max(m.x_mm + m.len_mm / 2, hi);
        m.x_mm = (mlo + mhi) / 2; m.len_mm = mhi - mlo;
        m.wid_mm = std::max(m.wid_mm, f[a].wid_mm);
        if (f[a].depth > m.depth) { m.depth = f[a].depth; m.s_centre = f[a].s_centre; }
        m.members++;
    }
    return out;
}

std::string clock_position(double s_pos, int sensors) {
    // sensor 0 at 12:00, increasing clockwise looking downstream
    int minutes = (int)std::lround(s_pos / sensors * 720) % 720;
    int h = minutes / 60; if (h == 0) h = 12;
    char buf[8];
    std::snprintf(buf, sizeof buf, "%d:%02d", h, minutes % 60);
    return buf;
}

void assess(std::vector<Anomaly>& as, const PipeSpec& p, const std::vector<double>& welds, int sensors,
            double tol) {
    for (auto& a : as) {
        auto it = std::upper_bound(welds.begin(), welds.end(), a.x_mm);
        a.joint = (int)(it - welds.begin()) + 1;
        a.from_weld_m = (a.x_mm - (it == welds.begin() ? 0.0 : *(it - 1))) / 1000;
        a.clock = clock_position(a.s_centre, sensors);
        a.assessed_depth = std::min(1.0, a.depth + tol);
        a.pf_b31g = burst_b31g(a.assessed_depth, a.len_mm, p);
        a.pf_mod = burst_mod_b31g(a.assessed_depth, a.len_mm, p);
        a.erf = p.maop_mpa / (0.72 * a.pf_mod);   // design factor 0.72
        if (a.assessed_depth >= 0.8 || a.erf >= 1.0) a.action = "REPAIR";
        else if (a.erf >= 0.9 || a.assessed_depth >= 0.6) a.action = "SCHEDULE";
        else a.action = "MONITOR";
    }
    std::sort(as.begin(), as.end(), [](const Anomaly& x, const Anomaly& y) { return x.erf > y.erf; });
}

} // namespace pia
