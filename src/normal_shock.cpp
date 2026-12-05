#include "normal_shock.h"

#include <cmath>
#include "EquilFlow.h"

using namespace std;

void updateNormalShock(double P, double T, double rho, double V, double M, double t, NormalShockState& shock)
{
    if (M >= 5.0)
    {
        const double second = round(t);
        if (abs(t - second) < 1e-8 && shock.lastT != second)
        {
            EquilFlow air("E10");
            air.NormalShock(P, T, V);
            const auto& mix = air.mix;
            const double a = sqrt(mix.gamma * mix.P / mix.rho);
            shock = {mix.P, mix.T, mix.rho, mix.U2, mix.U2 / a, a, rho / mix.rho, mix.gamma, 1000.0 * mix.h, second};
        }
        if (shock.lastT >= 0.0) {return;}
    }

    double P2 = P;
    double T2 = T;
    double rho2 = rho;
    double V2 = V;
    if (M > 1.0)
    {
        const double P_ratio = (2.0 * gamma_cpg * M * M - (gamma_cpg - 1.0)) / (gamma_cpg + 1.0);
        const double rho_ratio = (gamma_cpg + 1.0) * M * M / ((gamma_cpg - 1.0) * M * M + 2.0);
        P2 = P * P_ratio;
        T2 = T * P_ratio / rho_ratio;
        rho2 = rho * rho_ratio;
        V2 = V / rho_ratio;
    }

    const double a = sqrt(gamma_cpg * Rair * T2);
    const double cp = gamma_cpg * Rair / (gamma_cpg - 1.0);
    shock = {P2, T2, rho2, V2, V2 / a, a, rho / rho2, gamma_cpg, cp * T2, -1.0};
}
