#include "oblique_shock.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include "EquilFlow.h"
#include "normal_shock.h"

using namespace std;

const double pi = 3.14159265358979323846;
const double max_tangent_error = 1e-3;

static double suth(double T)
{
    return 1.458e-6 * pow(T, 1.5) / (T + 110.4);
}

static ObliqueShockState freestreamState(double P, double T, double rho, double V, double M, double lastT)
{
    const double a = sqrt(gamma_cpg * Rair * T);
    const double cp = gamma_cpg * Rair / (gamma_cpg - 1.0);
    return {P, T, rho, V, M, a, gamma_cpg, cp * T, suth(T), 0.71, M > 1.0 ? asin(1.0 / M) * 180.0 / pi : 90.0, false, lastT};
}

double effectiveDeflectionDeg(int type, double AoA_rad)
{
    if (type == 1) { return asin(cos(AoA_rad) * sin(40.6 * pi / 180.0)) * 180.0 / pi; }
    return 30.0 - AoA_rad * 180.0 / pi;
}

void updateObliqueShock(double P, double T, double rho, double V, double M, double theta_deg, double t,
                        const string& caseName, ObliqueShockState& shock)
{
    if (theta_deg <= 0.0) { shock = freestreamState(P, T, rho, V, M, -1.0); return; }

    if (M >= 5.0)
    {
        if (shock.lastT >= 0.0 && (t - shock.lastT) < 1.0 - 1e-8) { return; }

        //const string location = caseName + " at t=" + to_string(t) + " s";
        double beta_override = 0.0;
        // Reuse the preceding beta at known solver stalls - this took a lot of time to figure out...
        if ((caseName == "Elliptic_Base" && abs(t - 9.0) < 1e-8) || (caseName == "EC_g-3_a0" && abs(t - 43.0) < 1e-8))
        {
            beta_override = shock.beta;
        }

        // Print the inputs first in case EquilFlow stalls or exits inside the call
        // cerr << "Oblique shock for " << location << ", P=" << P << " Pa, T=" << T << " K, V=" << V << " m/s, M=" << M << ", theta=" << theta_deg << " deg, beta override=" << beta_override << " deg (0 = automatic)\n";
        
        EquilFlow air("E10");
        air.ObliqueShock(P, T, V, theta_deg, beta_override);
        const auto& mix = air.mix;

        if (beta_override > 0.0)
        {
            const double u_tangent = V * cos(mix.Beta * pi / 180.0);
            const double v_tangent = mix.U2 * cos((mix.Beta - theta_deg) * pi / 180.0);
        }

        const double a2 = sqrt(mix.gamma * mix.P / mix.rho);
        const double mu = (isfinite(mix.mu) && mix.mu > 0.0) ? mix.mu : suth(mix.T);
        const double Pr = (isfinite(mix.Pr) && mix.Pr > 0.0) ? mix.Pr : 0.71;
        shock = {mix.P, mix.T, mix.rho, mix.U2, mix.U2 / a2, a2, mix.gamma, 1000.0 * mix.h, mu, Pr, mix.Beta, true, t};
        return;
    }

    if (M <= 1.0) { shock = freestreamState(P, T, rho, V, M, -1.0); return; }

    // CPG weak oblique shock via bisection on theta-beta-M
    const double th = theta_deg * pi / 180.0, M2 = M * M, gp1 = gamma_cpg + 1.0, gm1 = gamma_cpg - 1.0;
    auto thetaFn = [&](double b) {
        return atan(2.0 * (M2 * sin(b) * sin(b) - 1.0) / (tan(b) * (M2 * (gamma_cpg + cos(2.0 * b)) + 2.0)));
    };
    const double s2 = (0.25 * gp1 * M2 - 1.0 + sqrt(gp1 * (1.0 + 0.5 * gm1 * M2 + gp1 * M2 * M2 / 16.0))) / (gamma_cpg * M2);
    const double b_max = asin(sqrt(clamp(s2, 0.0, 1.0)));
    if (th > thetaFn(b_max)) { shock = freestreamState(P, T, rho, V, M, -1.0); return; }

    double lo = asin(1.0 / M), hi = b_max;
    for (int i = 0; i < 60; ++i)
    {
        const double mid = 0.5 * (lo + hi);
        if (thetaFn(mid) < th) { lo = mid; } else { hi = mid; }
    }
    const double beta = 0.5 * (lo + hi), Mn1_2 = pow(M * sin(beta), 2);
    const double P_rat = 1.0 + 2.0 * gamma_cpg / gp1 * (Mn1_2 - 1.0);
    const double rho_rat = gp1 * Mn1_2 / (gm1 * Mn1_2 + 2.0);
    const double P2 = P * P_rat, rho2 = rho * rho_rat, T2 = T * P_rat / rho_rat;
    const double M2_post = sqrt((1.0 + 0.5 * gm1 * Mn1_2) / (gamma_cpg * Mn1_2 - 0.5 * gm1)) / sin(beta - th);
    const double a2 = sqrt(gamma_cpg * Rair * T2), cp = gamma_cpg * Rair / gm1;

    shock = {P2, T2, rho2, M2_post * a2, M2_post, a2, gamma_cpg, cp * T2, suth(T2), 0.71, beta * 180.0 / pi, true, -1.0};
}
