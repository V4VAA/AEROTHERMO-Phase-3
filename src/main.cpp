#include <cmath>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "heating.h"
#include "trajectory.h"

using namespace std;

namespace
{
    constexpr double kPi = 3.14159265358979323846;
    constexpr double kDegToRad = kPi / 180.0;

    // Baseline vehicle constants from AE4080 Phase 3 assignment
    constexpr double kEntryAlt = 120000.0;  // Initial altitude (m)
    constexpr double kMaxMass = 500.0;      // Maximum allowed total vehicle mass (kg)

    // Elliptic cone geometry: a = 1.5 m, b = 1.0 m, A_ref = pi * a * b
    constexpr double kEllipticSref = kPi * 1.5 * 1.0; // 4.712389 m^2
    constexpr double kEllipticRnose = 0.1;            // m

    // Bi-parabolic conoid geometry: c = 1.2 m, m_geom = 1.123812, delta_c1 = 30 deg
    // A_ref = (4/3) * c^2 * (m_geom / cos(delta_c1))^3 = 4.195564 m^2
    constexpr double kBiParaSref = 4.195564; // m^2
    constexpr double kBiParaRnose = 1.5;     // m

    // Structured container for one trajectory + aeroheating simulation case.
    // Angles are stored in degrees for readability and converted to radians at runtime.
    struct CaseConfig
    {
        string label;
        int type;           // 1 = Elliptic Cone, 2 = Bi-Parabolic Conoid
        double h0;          // Initial altitude (m)
        double V0;          // Initial velocity (m/s) - paired with gamma0 from Table 1
        double gamma0_deg;  // Initial flight path angle (deg)
        double AoA_deg;     // Angle of attack (deg)
        double m;           // Total vehicle mass (kg)
        double Sref;        // Reference area (m^2)
        double rnose;       // Effective nose radius (m)
    };
} // namespace

int main()
{
    // Table 1 (gamma0_deg, V0_m_s) reference pairs:
    //   -1 deg: 7999.9 | -2 deg: 7977.2 | -3 deg: 7939.8 | -4 deg: 7888.5
    //   -5 deg: 7823.9 (baseline)       | -6 deg: 7747.3 | -7 deg: 7659.9
    //   -8 deg: 7562.8 | -9 deg: 7457.5 | -10 deg: 7345.2
    const vector<CaseConfig> cases =
    {
        // -------------------- Baseline Cases --------------------
        {"Elliptic_Baseline", 1, kEntryAlt, 7823.9, -5.0,  0.0, kMaxMass, kEllipticSref, kEllipticRnose},
        {"BiPara_Baseline",   2, kEntryAlt, 7823.9, -5.0, 18.0, kMaxMass, kBiParaSref,   kBiParaRnose},

        // ---------- Elliptic Cone Design-Space Trades (L/D <= 0.15 => AoA <= 5.42 deg) ----------
        {"Elliptic_g-3_a0",   1, kEntryAlt, 7939.8, -3.0,  0.0, kMaxMass, kEllipticSref, kEllipticRnose},
        {"Elliptic_g-4_a0",   1, kEntryAlt, 7888.5, -4.0,  0.0, kMaxMass, kEllipticSref, kEllipticRnose},
        {"Elliptic_g-6_a0",   1, kEntryAlt, 7747.3, -6.0,  0.0, kMaxMass, kEllipticSref, kEllipticRnose},
        {"Elliptic_g-8_a0",   1, kEntryAlt, 7562.8, -8.0,  0.0, kMaxMass, kEllipticSref, kEllipticRnose},
        {"Elliptic_g-5_a2",   1, kEntryAlt, 7823.9, -5.0,  2.0, kMaxMass, kEllipticSref, kEllipticRnose},
        {"Elliptic_g-5_a5",   1, kEntryAlt, 7823.9, -5.0,  5.0, kMaxMass, kEllipticSref, kEllipticRnose},
        {"Elliptic_g-3_a5",   1, kEntryAlt, 7939.8, -3.0,  5.0, kMaxMass, kEllipticSref, kEllipticRnose},

        // ---------- Bi-Parabolic Design-Space Trades (L/D >= 0.30 => AoA >= 4.24 deg) ----------
        {"BiPara_g-3_a18",    2, kEntryAlt, 7939.8, -3.0, 18.0, kMaxMass, kBiParaSref,   kBiParaRnose},
        {"BiPara_g-4_a18",    2, kEntryAlt, 7888.5, -4.0, 18.0, kMaxMass, kBiParaSref,   kBiParaRnose},
        {"BiPara_g-6_a18",    2, kEntryAlt, 7747.3, -6.0, 18.0, kMaxMass, kBiParaSref,   kBiParaRnose},
        {"BiPara_g-8_a18",    2, kEntryAlt, 7562.8, -8.0, 18.0, kMaxMass, kBiParaSref,   kBiParaRnose},
        {"BiPara_g-5_a8",     2, kEntryAlt, 7823.9, -5.0,  8.0, kMaxMass, kBiParaSref,   kBiParaRnose},
        {"BiPara_g-5_a14",    2, kEntryAlt, 7823.9, -5.0, 14.0, kMaxMass, kBiParaSref,   kBiParaRnose},
        {"BiPara_g-5_a22",    2, kEntryAlt, 7823.9, -5.0, 22.0, kMaxMass, kBiParaSref,   kBiParaRnose}
    };

    const filesystem::path trajectory_dir = "data/trajectory";
    const filesystem::path heating_dir = "data/heating";
    for (const auto& directory : {trajectory_dir, heating_dir})
    {
        error_code directory_error;
        filesystem::create_directories(directory, directory_error);
        if (directory_error)
        {
            cerr << "Could not create " << directory << ": " << directory_error.message() << '\n';
            return 1;
        }
    }

    ofstream results("results.csv");
    if (!results)
    {
        cerr << "Could not open results.csv\n";
        return 1;
    }

    // Write both SI (W/m^2, J/m^2) and report units (W/cm^2, J/cm^2) for convenience
    results << setprecision(12)
            << "case,label,type,gamma0_deg,V0_m_s,AoA_deg,mass_kg,"
            << "stag_peak_W_m2,stag_peak_W_cm2,stag_peak_time_s,stag_load_J_m2,stag_load_J_cm2,"
            << "ref_peak_W_m2,ref_peak_W_cm2,ref_peak_time_s,ref_load_J_m2,ref_load_J_cm2\n";

    int case_number = 0;
    for (const auto& cfg : cases)
    {
        ++case_number;
        const string case_id = to_string(case_number);
        const double gamma0_rad = cfg.gamma0_deg * kDegToRad;
        const double AoA_rad = cfg.AoA_deg * kDegToRad;

        cout << "Running Case " << case_number << " (" << cfg.label << ")...\n";

        try
        {
            // 1. Simulate 3-DOF planar entry trajectory
            const vector<vector<double>> history =
                trajectory(cfg.type, cfg.h0, cfg.V0, gamma0_rad, AoA_rad, cfg.m, cfg.Sref);

            const filesystem::path trajectory_path = trajectory_dir / ("trajectory_" + case_id + ".csv");
            ofstream trajectory_file(trajectory_path);
            if (!trajectory_file)
            {
                cerr << "Could not open " << trajectory_path << '\n';
                return 1;
            }

            trajectory_file << setprecision(12) << "case,time_s,V_m_s,gamma_rad,h_m\n";
            for (const auto& state : history)
            {
                trajectory_file << case_number << ',' << state[0] << ',' << state[1]
                                << ',' << state[2] << ',' << state[3] << '\n';
            }
            trajectory_file.close();
            if (!trajectory_file)
            {
                cerr << "Could not finish writing " << trajectory_path << '\n';
                return 1;
            }
            cout << "  Trajectory done (" << history.size() << " steps, t_final = "
                 << history.back()[0] << " s)\n";

            // 2. Stagnation-point aerodynamic heating (Fay-Riddell / Sutton-Graves)
            const filesystem::path stag_path = heating_dir / ("heating_stag_" + case_id + ".txt");
            ofstream stag_file(stag_path);
            if (!stag_file)
            {
                cerr << "Could not open " << stag_path << '\n';
                return 1;
            }
            const vector<double> stag = heating(history, cfg.rnose, stag_file);
            stag_file.close();
            if (!stag_file)
            {
                cerr << "Could not finish writing " << stag_path << '\n';
                return 1;
            }

            // 3. Non-stagnation aerodynamic heating at X = 0.875 m (Reference Temp/Enthalpy)
            const filesystem::path ref_path = heating_dir / ("heating_ref_" + case_id + ".txt");
            ofstream ref_file(ref_path);
            if (!ref_file)
            {
                cerr << "Could not open " << ref_path << '\n';
                return 1;
            }
            const vector<double> ref = refTempHeating(history, cfg.type, AoA_rad, cfg.rnose, ref_file);
            ref_file.close();
            if (!ref_file)
            {
                cerr << "Could not finish writing " << ref_path << '\n';
                return 1;
            }

            // Convert W/m^2 -> W/cm^2 and J/m^2 -> J/cm^2 by dividing by 1e4
            results << case_number << ',' << cfg.label << ',' << cfg.type << ','
                    << cfg.gamma0_deg << ',' << cfg.V0 << ',' << cfg.AoA_deg << ',' << cfg.m << ','
                    << stag[0] << ',' << stag[0] / 1.0e4 << ',' << stag[1] << ','
                    << stag[2] << ',' << stag[2] / 1.0e4 << ','
                    << ref[0] << ',' << ref[0] / 1.0e4 << ',' << ref[1] << ','
                    << ref[2] << ',' << ref[2] / 1.0e4 << '\n';

            cout << "  Stag peak: " << fixed << setprecision(2) << stag[0] / 1.0e4
                 << " W/cm^2 (load " << stag[2] / 1.0e4 << " J/cm^2)\n"
                 << "  Ref  peak: " << ref[0] / 1.0e4
                 << " W/cm^2 (load " << ref[2] / 1.0e4 << " J/cm^2)\n\n";
        }
        catch (const exception& e)
        {
            cerr << "  Case " << case_number << " (" << cfg.label
                 << ") aborted: " << e.what() << "\n\n";
        }
    }

    return 0;
}