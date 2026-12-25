#include "pia/pia.hpp"
#include <algorithm>
#include <cmath>
#include <queue>

namespace pia {

void normalise(Grid& g) {
    std::vector<float> col(g.nx);
    for (int s = 0; s < g.ns; ++s) {
        for (int i = 0; i < g.nx; ++i) col[i] = g.at(i, s);
        std::nth_element(col.begin(), col.begin() + g.nx / 2, col.end());
        float med = col[g.nx / 2];
        for (int i = 0; i < g.nx; ++i) g.at(i, s) = g.at(i, s) / med - 1.f;
    }
}

// A girth weld lights up (nearly) every sensor in the same axial row.
std::vector<double> find_welds(const Grid& g, double dx_mm) {
    std::vector<double> welds;
    int start = -1;
    for (int i = 0; i <= g.nx; ++i) {
        bool ring = false;
        if (i < g.nx) {
            int hot = 0;
            for (int s = 0; s < g.ns; ++s) hot += g.at(i, s) > 0.3f;
            ring = hot >= 0.9 * g.ns;
        }
        if (ring && start < 0) start = i;
        if (!ring && start >= 0) { welds.push_back((start + i - 1) / 2.0 * dx_mm); start = -1; }
    }
    return welds;
}

std::vector<Feature> find_features(const Grid& g, const std::vector<double>& welds,
                                   double dx_mm, float thr) {
    std::vector<uint8_t> hot((size_t)g.nx * g.ns, 0);
    for (size_t k = 0; k < hot.size(); ++k) hot[k] = g.v[k] > thr;
    for (double w : welds) {                       // mask weld rows
        int c = (int)std::lround(w / dx_mm);
        for (int i = std::max(0, c - 6); i <= std::min(g.nx - 1, c + 6); ++i)
            std::fill(hot.begin() + (size_t)i * g.ns, hot.begin() + (size_t)(i + 1) * g.ns, 0);
    }

    std::vector<Feature> out;
    std::vector<uint8_t> seen(hot.size(), 0);
    std::queue<std::pair<int, int>> q;
    for (int i = 0; i < g.nx; ++i)
        for (int s = 0; s < g.ns; ++s) {
            size_t k = (size_t)i * g.ns + s;
            if (!hot[k] || seen[k]) continue;
            // flood fill, 8-neighbours, wrapping round the pipe circumference
            std::vector<uint8_t> occ(g.ns, 0);
            Feature f{i, i, 0, 0, 0, 0, 0, 0, 0, 0, 0};
            seen[k] = 1; q.push({i, s});
            while (!q.empty()) {
                auto [a, b] = q.front(); q.pop();
                f.cells++; occ[b] = 1;
                f.i0 = std::min(f.i0, a); f.i1 = std::max(f.i1, a);
                f.peak = std::max(f.peak, g.at(a, b));
                for (int da = -1; da <= 1; ++da)
                    for (int db = -1; db <= 1; ++db) {
                        int na = a + da, nb = (b + db + g.ns) % g.ns;
                        if (na < 0 || na >= g.nx) continue;
                        size_t nk = (size_t)na * g.ns + nb;
                        if (hot[nk] && !seen[nk]) { seen[nk] = 1; q.push({na, nb}); }
                    }
            }
            if (f.i1 - f.i0 < 1 || f.cells < 3) continue;   // reject single-sample spikes
            // smallest arc covering the occupied sensors = ring minus largest empty gap
            int best_gap = 0, best_end = 0;
            for (int st = 0; st < g.ns; ++st) {
                if (occ[st]) continue;
                int len = 0;
                while (len < g.ns && !occ[(st + len) % g.ns]) len++;
                if (len > best_gap) { best_gap = len; best_end = (st + len) % g.ns; }
            }
            f.s0 = best_end;
            f.width_s = g.ns - best_gap;
            f.s_centre = std::fmod(f.s0 + f.width_s / 2.0, g.ns);
            out.push_back(f);
        }
    return out;
}

static void raw_size(Feature& f, const PipeSpec& p, const ScanSpec& sc) {
    f.x_mm = (f.i0 + f.i1 + 1) / 2.0 * sc.dx_mm;
    f.len_mm = (f.i1 - f.i0 + 1) * sc.dx_mm;
    f.wid_mm = f.width_s * M_PI * p.od_mm / sc.sensors;
}

static double depth_from_peak(double peak, double L, double W) {
    double shape = (1 - std::exp(-std::max(L, 5.0) / 15)) * (1 - std::exp(-std::max(W, 5.0) / 15));
    return peak / shape;
}

void size_features(std::vector<Feature>& fs, const PipeSpec& p, const ScanSpec& sc, const Calibration& c) {
    for (auto& f : fs) {
        raw_size(f, p, sc);
        f.len_mm = std::max(5.0, c.la * f.len_mm + c.lb);
        f.wid_mm = std::max(5.0, c.wa * f.wid_mm + c.wb);
        f.depth = std::clamp(c.da * depth_from_peak(f.peak, f.len_mm, f.wid_mm) + c.db, 0.0, 1.0);
    }
}

static void fit(const std::vector<double>& x, const std::vector<double>& y, double& a, double& b) {
    double n = x.size(), sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (size_t k = 0; k < x.size(); ++k) { sx += x[k]; sy += y[k]; sxx += x[k] * x[k]; sxy += x[k] * y[k]; }
    a = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    b = (sy - a * sx) / n;
}

// Like a pull-test on a spool with machined defects: run once on known truth,
// fit raw measurements to true sizes, then reuse the fit on every other run.
Calibration calibrate(const PipeSpec& p, const ScanSpec& sc, uint32_t seed) {
    Truth t;
    Grid g = simulate(p, sc, seed, t);
    normalise(g);
    auto fs = find_features(g, find_welds(g, sc.dx_mm), sc.dx_mm);
    Calibration c;
    std::vector<double> lr, lt, wr, wt;
    std::vector<std::pair<Feature*, const Defect*>> pairs;
    for (auto& f : fs) {
        raw_size(f, p, sc);
        const Defect* hit = nullptr; int n = 0;
        for (auto& d : t.defects)
            if (std::fabs(d.x_mm - f.x_mm) < f.len_mm / 2 + 20) { hit = &d; n++; }
        if (n != 1) continue;                     // skip interacting pairs
        pairs.push_back({&f, hit});
        lr.push_back(f.len_mm); lt.push_back(hit->len_mm);
        wr.push_back(f.wid_mm); wt.push_back(hit->wid_mm);
    }
    fit(lr, lt, c.la, c.lb);
    fit(wr, wt, c.wa, c.wb);
    std::vector<double> dr, dt;
    for (auto& [f, d] : pairs) {
        double L = std::max(5.0, c.la * f->len_mm + c.lb), W = std::max(5.0, c.wa * f->wid_mm + c.wb);
        dr.push_back(depth_from_peak(f->peak, L, W)); dt.push_back(d->depth);
    }
    fit(dr, dt, c.da, c.db);
    return c;
}

} // namespace pia
