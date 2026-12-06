#include "oblique_shock.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <future>
#include <memory>
#include <thread>
#include "EquilFlow.h"
#include "normal_shock.h"

using namespace std;

const double pi = 3.14159265358979323846;
const int eq_timeout_ms = 2000; // timeout for EquilFlow::ObliqueShock (ms)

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

void updateObliqueShock(double P, double T, double rho, double V, double M, double theta_deg, double t, ObliqueShockState& shock)
{
    if (theta_deg <= 0.0) { shock = freestreamState(P, T, rho, V, M, -1.0); return; }

    if (M >= 5.0)
    {
        if (shock.lastT >= 0.0 && (t - shock.lastT) < 1.0 - 1e-8) { return; }

        auto prom = make_shared<promise<ObliqueShockState>>();
        auto fut = prom->get_future();
        thread([prom, P, T, V, theta_deg, t]() {
            try
            {
                EquilFlow air("E10");
                air.ObliqueShock(P, T, V, theta_deg, 0.0);
                const auto& m = air.mix;
                const bool ok = isfinite(m.P) && isfinite(m.T) && isfinite(m.rho) && isfinite(m.U2) &&
                                isfinite(m.gamma) && isfinite(m.h) && isfinite(m.Beta) &&
                                m.P > 0.0 && m.T > 0.0 && m.rho > 0.0 && m.U2 > 0.0 && m.gamma > 1.0 &&
                                m.Beta > theta_deg && m.Beta < 90.0;
                if (ok)
                {
                    const double a2 = sqrt(m.gamma * m.P / m.rho);
                    const double mu2 = (isfinite(m.mu) && m.mu > 0.0) ? m.mu : suth(m.T);
                    const double Pr2 = (isfinite(m.Pr) && m.Pr > 0.0) ? m.Pr : 0.71;
                    prom->set_value({m.P, m.T, m.rho, m.U2, m.U2 / a2, a2, m.gamma, 1000.0 * m.h, mu2, Pr2, m.Beta, true, t});
                    return;
                }
            }
            catch (...) {}
            prom->set_value({0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.4, 0.0, 0.0, 0.71, 0.0, false, t});
        }).detach();

        if (fut.wait_for(chrono::milliseconds(eq_timeout_ms)) == future_status::ready)
        {
            const ObliqueShockState res = fut.get();
            if (res.attached) { shock = res; return; }
        }
        shock = freestreamState(P, T, rho, V, M, t);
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