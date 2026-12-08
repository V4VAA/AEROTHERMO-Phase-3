#include "heating.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <ostream>
#include "EquilFlow.h"
#include "normal_shock.h"
#include "oblique_shock.h"
#include "std_atmosphere.h"

using namespace std;

const double pi = 3.14159265358979323846;

static double sutherland(double T)
{
    return 1.458e-6 * pow(T, 1.5) / (T + 110.4);
}

vector<double> heating(const vector<vector<double>>& history, double rnose, ostream& pesst)
{
    const double T_w = 300.0; // cold wall assumption
    const double mu_w = sutherland(T_w);
    double peak = 0.0, peak_time = 0.0, heat_load = 0.0, prev_q = 0.0, prev_t = 0.0;
    double rho_e = 0.0, FayRiddell = 0.0;
    bool first = true;
    NormalShockState shock{};
    EquilFlow air("E10");

    pesst << " Time(s)     rho(kg/m3)    Pe (N/m2)    V (m/s)     qdot(W/m2)        J (J/m2)\n" << setprecision(12);

    for (const auto& state : history)
    {
        const double t = state[0]; 
        const double V = state[1];
        const double h = state[3];

        const vector<double> atm = std_atmosphere(h < 0.0 ? 0.0 : h, 0.0);
        const double P_inf = atm[0];
        const double rho_inf = atm[3];
        const double M = V / atm[5];

        const double prevShockT = shock.lastT;
        updateNormalShock(P_inf, atm[1], rho_inf, V, M, t, shock);
        const double P_e = shock.P * pow(1.0 + 0.5 * (shock.gamma - 1.0) * shock.M * shock.M, shock.gamma / (shock.gamma - 1.0));

        if (shock.lastT >= 0.0 && shock.lastT != prevShockT)
        {
            const double h_e = shock.h + 0.5 * shock.V * shock.V;
            air.Composition(2, P_e, h_e / 1000.0);
            rho_e = air.mix.rho;
            const double mu_e = air.mix.mu;
            const double Pr_e = air.mix.Pr;
            air.Composition(1, T_w, P_e);

            FayRiddell = 0.763 * pow(Pr_e, -0.6) * pow(air.mix.rho * mu_w, 0.1) * pow(rho_e * mu_e, 0.4) * (h_e - 1000.0 * air.mix.h);
        }

        double q = 0.0;
        if (shock.lastT >= 0.0 && M >= 5.0)
        {
            q = FayRiddell * sqrt(sqrt(2.0 * max(P_e - P_inf, 0.0) / rho_e) / rnose);
        }
        else if (M >= 1.2)
        {
            q = 1.74153e-4 * sqrt(rho_inf / rnose) * pow(V, 3);
        }

        if (first || q > peak)
        {
            peak = q;
            peak_time = t;
        }
        if (!first)
        {
            heat_load += 0.5 * (prev_q + q) * (t - prev_t);
        }
        pesst << t << ' ' << rho_inf << ' ' << P_e << ' ' << V << ' ' << q << ' ' << heat_load << '\n';
        prev_q = q;
        prev_t = t;
        first = false;
    }

    return {peak, peak_time, heat_load};
}

vector<double> refTempHeating(const vector<vector<double>>& history, int type, double AoA, double rnose, const string& caseName, ostream& pesst)
{
    const double T_w = 300.0, Pr_cpg = 0.71, cp = gamma_cpg * Rair / (gamma_cpg - 1.0);
    const double theta_deg = effectiveDeflectionDeg(type, AoA);
    double s;
    if (type == 1)
    {
        s = 0.952379 + rnose * (0.5 * pi - 40.6 * pi / 180.0);
    }
    else
    {
        s = 1.010363;
    }

    double peak = 0.0, peak_time = 0.0, heat_load = 0.0, prev_q = 0.0, prev_t = 0.0, q_eval = 0.0;
    bool first = true;
    ObliqueShockState shock{};
    EquilFlow air("E10");

    pesst << " Time(s)     rho(kg/m3)    Pe (N/m2)    V (m/s)     qdot(W/m2)        J (J/m2)\n" << setprecision(12);

    for (const auto& state : history)
    {
        const double t = state[0];
        const double V = state[1];
        const double h = state[3];
        const vector<double> atm = std_atmosphere(h < 0.0 ? 0.0 : h, 0.0);
        const double M = V / atm[5];
        const double prevShockT = shock.lastT;

        updateObliqueShock(atm[0], atm[1], atm[3], V, M, theta_deg, t, caseName, shock);

        const bool eq = (M >= 5.0);
        const bool eval = shock.attached && (eq ? (shock.lastT >= 0.0 && shock.lastT != prevShockT) : (M >= 1.2));
        if (eval)
        {
            double h_w = cp * T_w;
            if (eq)
            {
                air.Composition(1, T_w, shock.P);
                h_w = 1000.0 * air.mix.h;
            }

            const double log10_Re_T = 6.421 * exp(1.209e-4 * pow(shock.M, 2.641));
            bool turb = false;
            double rho_s = 0.0;
            double mu_s = 0.0; 
            double Pr_s = eq ? shock.Pr : Pr_cpg;
            double h_r = shock.h;
            q_eval = 0.0;

            for (int pass = 0; pass < 2; ++pass)
            {
                for (int k = 0; k < (eq ? 2 : 1); ++k)
                {
                    h_r = shock.h + (turb ? cbrt(Pr_s) : sqrt(Pr_s)) * 0.5 * shock.V * shock.V;
                    const double h_s = shock.h + 0.5 * (h_w - shock.h) + 0.22 * (h_r - shock.h);
                    if (eq)
                    {
                        air.Composition(2, shock.P, h_s / 1000.0);
                        rho_s = air.mix.rho;
                        mu_s = air.mix.mu;
                        Pr_s = air.mix.Pr;
                    }
                    else
                    {
                        const double T_s = h_s / cp;
                        rho_s = shock.P / (Rair * T_s);
                        mu_s = sutherland(T_s);
                        Pr_s = Pr_cpg;
                    }
                }
                const double Re = rho_s * shock.V * s / mu_s;
                if (!turb && log10(Re) >= log10_Re_T)
                {
                    turb = true; 
                    continue;
                }
                double C_H;
                if (turb)
                {
                    C_H = sqrt(2.0) * 0.0296 / pow(Re, 0.2) / pow(Pr_s, 2.0 / 3.0);
                }
                else
                {
                    C_H = sqrt(3.0) * 0.332 / sqrt(Re) / pow(Pr_s, 2.0 / 3.0);
                }

                q_eval = rho_s * shock.V * C_H * (h_r - h_w);
                break;
            }
        }

        const double q = (shock.attached && (eq || M >= 1.2)) ? q_eval : 0.0;
        if (first || q > peak) 
        { 
            peak = q; 
            peak_time = t;
        }
        if (!first)
        { 
            heat_load += 0.5 * (prev_q + q) * (t - prev_t);
        }
        pesst << t << ' ' << atm[3] << ' ' << shock.P << ' ' << V << ' ' << q << ' ' << heat_load << '\n';
        prev_q = q;
        prev_t = t;
        first = false;
    }

    return {peak, peak_time, heat_load};
}
