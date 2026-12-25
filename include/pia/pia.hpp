// Pipeline Inspection Analyzer - core types and functions.
// Synthetic MFL-style in-line inspection data -> welds, anomalies, sizing,
// interaction, ASME B31G / modified B31G assessment, and a dig list.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace pia {

struct PipeSpec {
    double od_mm = 610.0;    // 24 inch line pipe
    double wt_mm = 9.5;      // wall thickness
    double smys_mpa = 359.0; // API 5L X52
    double maop_mpa = 7.0;   // max allowable operating pressure
};

struct ScanSpec {
    double length_m = 600.0;
    double dx_mm = 5.0;  // axial sample spacing
    int sensors = 96;    // sensors around the circumference
    double noise = 0.01; // sensor noise (fraction of baseline)
};

struct Defect {           // ground truth metal loss
    double x_mm, s_pos;   // axial centre, circumferential centre (sensor units)
    double depth, len_mm, wid_mm; // depth as fraction of wall thickness
};

struct Truth {
    std::vector<Defect> defects;
    std::vector<double> welds_mm;
    int spikes = 0;
};

struct Grid {  // row = axial sample, column = sensor
    int nx = 0, ns = 0;
    std::vector<float> v;
    float& at(int i, int s) { return v[(size_t)i * ns + s]; }
    float at(int i, int s) const { return v[(size_t)i * ns + s]; }
};

Grid simulate(const PipeSpec&, const ScanSpec&, uint32_t seed, Truth& truth);

struct Feature {
    int i0, i1;        // axial sample range
    int s0, width_s;   // start sensor and width in sensors (wraps around)
    int cells;
    float peak;        // peak normalised signal
    double x_mm, len_mm, wid_mm, depth; // sized values
    double s_centre;
};

struct Calibration {   // linear fits from a known calibration run
    double la = 1, lb = 0, wa = 1, wb = 0, da = 1, db = 0;
};

struct Anomaly {       // one feature or an interacting cluster
    double x_mm, len_mm, wid_mm, depth, s_centre;
    int members = 1;
    int joint = 0; double from_weld_m = 0; std::string clock;
    double assessed_depth = 0, pf_b31g = 0, pf_mod = 0, erf = 0;
    std::string action;
};

// Signal processing
void normalise(Grid& g);                                   // per-sensor median baseline
std::vector<double> find_welds(const Grid& g, double dx_mm);
std::vector<Feature> find_features(const Grid& g, const std::vector<double>& welds,
                                   double dx_mm, float threshold = 0.06f);
void size_features(std::vector<Feature>& f, const PipeSpec&, const ScanSpec&, const Calibration&);
Calibration calibrate(const PipeSpec&, const ScanSpec&, uint32_t seed);

// Interaction + assessment
std::vector<Anomaly> interact(const std::vector<Feature>& f, const PipeSpec&, const ScanSpec&);
double burst_b31g(double depth_frac, double len_mm, const PipeSpec&);
double burst_mod_b31g(double depth_frac, double len_mm, const PipeSpec&);
// depth_tol: tool sizing tolerance added to measured depth before assessment (conservative)
void assess(std::vector<Anomaly>& a, const PipeSpec&, const std::vector<double>& welds, int sensors,
            double depth_tol = 0.10);
std::string clock_position(double s_pos, int sensors);

} // namespace pia
