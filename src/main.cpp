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

struct Case { string name; int type; double h0, V0, gamma_deg, AoA_deg, m, Sref, rnose; };

int main()
{
    const double pi = 3.14159265358979323846, d2r = pi / 180.0;
    const double h0 = 120000.0, m = 500.0, S_ec = pi * 1.5 * 1.0, S_bp = 4.195564;

    const vector<Case> cases = {
        // Baselines
        //{"Elliptic_Base", 1, h0, 7823.9, -5.0,  0.0, m, S_ec, 0.1},
        //{"BiPara_Base",   2, h0, 7823.9, -5.0, 18.0, m, S_bp, 1.5},
        // Elliptic cone trades (L/D <= 0.15 => AoA <= 5.42 deg)
        //{"EC_g-3_a0",     1, h0, 7939.8, -3.0,  0.0, m, S_ec, 0.1},
        //{"EC_g-4_a0",     1, h0, 7888.5, -4.0,  0.0, m, S_ec, 0.1},
        //{"EC_g-6_a0",     1, h0, 7747.3, -6.0,  0.0, m, S_ec, 0.1},
        //{"EC_g-8_a0",     1, h0, 7562.8, -8.0,  0.0, m, S_ec, 0.1},
        //{"EC_g-5_a2",     1, h0, 7823.9, -5.0,  2.0, m, S_ec, 0.1},
        {"EC_g-5_a5",     1, h0, 7823.9, -5.0,  5.0, m, S_ec, 0.1},
        {"EC_g-3_a5",     1, h0, 7939.8, -3.0,  5.0, m, S_ec, 0.1},
        // Bi-parabolic trades (L/D >= 0.30 => AoA >= 4.24 deg)
        {"BP_g-3_a18",    2, h0, 7939.8, -3.0, 18.0, m, S_bp, 1.5},
        {"BP_g-4_a18",    2, h0, 7888.5, -4.0, 18.0, m, S_bp, 1.5},
        {"BP_g-6_a18",    2, h0, 7747.3, -6.0, 18.0, m, S_bp, 1.5},
        {"BP_g-8_a18",    2, h0, 7562.8, -8.0, 18.0, m, S_bp, 1.5},
        {"BP_g-5_a8",     2, h0, 7823.9, -5.0,  8.0, m, S_bp, 1.5},
        {"BP_g-5_a14",    2, h0, 7823.9, -5.0, 14.0, m, S_bp, 1.5},
        {"BP_g-5_a22",    2, h0, 7823.9, -5.0, 22.0, m, S_bp, 1.5}
    };

    const filesystem::path traj_dir = "data/trajectory", heat_dir = "data/heating";
    filesystem::create_directories(traj_dir);
    filesystem::create_directories(heat_dir);

    ofstream results("results.csv");
    if (!results) { cerr << "Could not open results.csv\n"; return 1; }
    results << setprecision(12)
            << "case,name,type,gamma0_deg,V0_m_s,AoA_deg,"
            << "stag_peak_W_cm2,stag_peak_s,stag_load_J_cm2,"
            << "ref_peak_W_cm2,ref_peak_s,ref_load_J_cm2\n";

    int id = 0;
    bool caseFailed = false;
    for (const auto& c : cases)
    {
        const string sid = to_string(++id);
        cout << "Case " << sid << " (" << c.name << ")...\n";
        try
        {
            const auto history = trajectory(c.type, c.h0, c.V0, c.gamma_deg * d2r, c.AoA_deg * d2r, c.m, c.Sref);
            ofstream traj_file(traj_dir / ("trajectory_" + sid + ".csv"));
            traj_file << setprecision(12) << "case,time_s,V_m_s,gamma_rad,h_m\n";
            for (const auto& s : history) { traj_file << id << ',' << s[0] << ',' << s[1] << ',' << s[2] << ',' << s[3] << '\n'; }

            ofstream stag_file(heat_dir / ("heating_stag_" + sid + ".txt"));
            const auto stag = heating(history, c.rnose, stag_file);

            ofstream ref_file(heat_dir / ("heating_ref_" + sid + ".txt"));
            const auto ref = refTempHeating(history, c.type, c.AoA_deg * d2r, c.rnose, c.name, ref_file);

            results << id << ',' << c.name << ',' << c.type << ',' << c.gamma_deg << ',' << c.V0 << ',' << c.AoA_deg << ','
                    << stag[0] / 1e4 << ',' << stag[1] << ',' << stag[2] / 1e4 << ','
                    << ref[0] / 1e4 << ',' << ref[1] << ',' << ref[2] / 1e4 << '\n';

            cout << fixed << setprecision(2)
                 << "  Done (" << history.back()[0] << " s) | Stag: " << stag[0] / 1e4 << " W/cm2, " << stag[2] / 1e4
                 << " J/cm2 | Ref: " << ref[0] / 1e4 << " W/cm2, " << ref[2] / 1e4 << " J/cm2\n";
        }
        catch (const exception& e)
        {
            cerr << "Case " << sid << " (" << c.name << ") aborted: " << e.what() << '\n';
            caseFailed = true;
        }
    }
    return caseFailed ? 1 : 0;
}
