#include "heating.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <ostream>
#include "EquilFlow.h"
#include "normal_shock.h"
#include "std_atmosphere.h"

using namespace std;

static double stagnationPressure(const NormalShockState& shock)
{
    return shock.P * pow(1.0 + 0.5 * (shock.gamma - 1.0) * shock.M * shock.M, shock.gamma / (shock.gamma - 1.0));
}

vector<double> heating(const vector<vector<double>>& history, double rnose, ostream& pesst)
{
    const double T_w = 300.0; //cold wall assumption
    const double mu_w = 1.458e-6 * pow(T_w, 1.5) / (T_w + 110.4);

    double peak = 0.0;
    double peak_time = 0.0;
    double heat_load = 0.0;
    double prev_q = 0.0;
    double prev_t = 0.0;
    bool first = true;
    NormalShockState shock{};
    double rho_e = 0.0;
    double FayRiddell = 0.0;

    pesst << " Time(s)     rho(kg/m3)    Pe (N/m2)    V (m/s)     qdot(W/m2)        J (J/m2)\n" << setprecision(12);

    for (const auto& state : history)
    {
        const double t = state[0];
        const double V = state[1];
        const double h = state[3];

        const vector<double> atmosphere = std_atmosphere(h < 0.0 ? 0.0 : h, 0.0);
        const double P_inf = atmosphere[0];
        const double rho_inf = atmosphere[3];
        const double M = V / atmosphere[5];

        //Normal shock updates
        const double prevShockT = shock.lastT;
        updateNormalShock(P_inf, atmosphere[1], rho_inf, V, M, t, shock);
        const double P_e = stagnationPressure(shock);
        if (shock.lastT >= 0.0 && shock.lastT != prevShockT)
        {
            EquilFlow air("E10");
            const double h_e = shock.h + 0.5 * shock.V * shock.V;
            air.Composition(2, P_e, h_e / 1000.0);
            rho_e = air.mix.rho;
            const double mu_e = air.mix.mu;
            const double Pr_e = air.mix.Pr;

            air.Composition(1, T_w, P_e);
            const double rho_w = air.mix.rho;
            const double h_w = 1000.0 * air.mix.h;

            //constant when shock is not updated
            FayRiddell = 0.763 * pow(Pr_e, -0.6) * pow(rho_w * mu_w, 0.1) * pow(rho_e * mu_e, 0.4) * (h_e - h_w);
        }
        
        //Stagnation point heating
        double q = 0.0;
        if (shock.lastT >= 0.0 && M >= 5.0)
        {
            //Stagnation point heating with Fay-Riddell
            const double pressureDrop = max(P_e - P_inf, 0.0);
            const double grad_u_e = sqrt(2.0 * pressureDrop / rho_e) / rnose;
            q = FayRiddell * sqrt(grad_u_e);
        }
        else if (M >= 1.2)
        {
            //Stagnation point heating with Sutton-Graves
            q = 1.74153e-4 * sqrt(rho_inf / rnose) * pow(V, 3);
        }

        if (first || q > peak)
        {
            peak = q;
            peak_time = t;
        }
        if (!first) {heat_load += 0.5 * (prev_q + q) * (t - prev_t);}
        pesst << t << ' ' << rho_inf << ' ' << P_e << ' ' << V << ' ' << q << ' ' << heat_load << '\n';
        prev_q = q;
        prev_t = t;
        first = false;
    }

    return {peak, peak_time, heat_load};
}
