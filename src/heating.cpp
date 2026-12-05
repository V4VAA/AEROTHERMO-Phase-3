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

namespace
{
    constexpr double kPi = 3.14159265358979323846;
    constexpr double kColdWallTemp = 300.0; // Cold wall assumption (K)
    constexpr double kPrCpg = 0.71;         // CPG Prandtl number for air

    // Surface running lengths to X = 0.875 m interpolated from Phase 3 Data.xlsx
    constexpr double kEllipticConeSCone = 0.952379; // m (cone frustum only, starts at X = 0.1519 m)
    constexpr double kEllipticSideAngleRad = 40.6 * kPi / 180.0;
    constexpr double kBiParaS = 1.010363;           // m (sharp leading edge at X = 0)

    // Boundary-layer correlation parameters (adjust if class notes specify different values)
    constexpr double kTransitionRe = 1.0e6;            // Laminar-to-turbulent transition Re_s*
    constexpr double kLaminarConeFactor = 1.7320508075688772; // Mangler factor sqrt(3) for cone
    constexpr double kTurbulentConeFactor = 1.15;      // Turbulent cone-to-flat-plate factor
    constexpr double kMinRefTempMach = 1.2;            // Lower Mach cutoff (also cuts off on shock detachment)

    // Sutherland's dynamic viscosity law for air (Pa*s)
    double sutherlandViscosity(double T)
    {
        return 1.458e-6 * pow(T, 1.5) / (T + 110.4);
    }

    // Evaluates local heat flux (W/m^2) from reference state properties using
    // Eckert's reference enthalpy/temperature Stanton number correlations.
    double stantonHeatFlux(double rho_star, double mu_star, double Pr_star,
                           double u_e, double s, double h_r, double h_w,
                           bool turbulent)
    {
        if (rho_star <= 0.0 || mu_star <= 0.0 || Pr_star <= 0.0 || u_e <= 0.0 || s <= 0.0)
        {
            return 0.0;
        }
        const double dh = h_r - h_w;
        if (dh <= 0.0) { return 0.0; }

        const double Re_star = rho_star * u_e * s / mu_star;
        if (Re_star <= 0.0) { return 0.0; }

        double C_H = 0.0;
        if (turbulent)
        {
            // Turbulent flat-plate correlation scaled for cone geometry
            C_H = kTurbulentConeFactor * 0.0296 / (pow(Re_star, 0.2) * pow(Pr_star, 2.0 / 3.0));
        }
        else
        {
            // Laminar Blasius correlation scaled by Mangler cone factor sqrt(3)
            C_H = kLaminarConeFactor * 0.332 / (sqrt(Re_star) * pow(Pr_star, 2.0 / 3.0));
        }

        return rho_star * u_e * C_H * dh;
    }

    // Computes equilibrium reference-enthalpy heat flux (W/m^2) for M >= 5.0
    // using EquilFlow at the post-oblique-shock edge pressure P_e.
    double equilibriumRefEnthalpyFlux(const ObliqueShockState& shock, double s)
    {
        if (!shock.attached || shock.P <= 0.0 || shock.V <= 0.0)
        {
            return 0.0;
        }

        EquilFlow air("E10");

        // Cold-wall enthalpy at (T_w, P_e)
        air.Composition(1, kColdWallTemp, shock.P);
        if (!isfinite(air.mix.h)) { return 0.0; }
        const double h_w = 1000.0 * air.mix.h; // Convert kJ/kg -> J/kg

        const double h_e = shock.h;
        const double u_e = shock.V;
        const double ke = 0.5 * u_e * u_e;

        // Helper lambda to converge Eckert's reference enthalpy state for either
        // laminar (r = Pr^(1/2)) or turbulent (r = Pr^(1/3)) recovery factor.
        auto evalState = [&](bool turbulent, double& rho_star, double& mu_star,
                             double& Pr_star, double& h_r) -> bool
        {
            Pr_star = (isfinite(shock.Pr) && shock.Pr > 0.0) ? shock.Pr : kPrCpg;
            rho_star = 0.0;
            mu_star = 0.0;
            h_r = h_e;

            // Two fixed-point iterations converge Pr* and h* tightly
            for (int iter = 0; iter < 2; ++iter)
            {
                const double r = turbulent ? cbrt(Pr_star) : sqrt(Pr_star);
                h_r = h_e + r * ke;
                const double h_star = h_e + 0.5 * (h_w - h_e) + 0.22 * (h_r - h_e);

                air.Composition(2, shock.P, h_star / 1000.0);
                if (!isfinite(air.mix.rho) || air.mix.rho <= 0.0) { return false; }

                rho_star = air.mix.rho;
                mu_star = (isfinite(air.mix.mu) && air.mix.mu > 0.0)
                              ? air.mix.mu
                              : sutherlandViscosity(max(air.mix.T, kColdWallTemp));
                Pr_star = (isfinite(air.mix.Pr) && air.mix.Pr > 0.0) ? air.mix.Pr : kPrCpg;
            }
            return true;
        };

        // First evaluate laminar reference state and check transition Reynolds number
        double rho_star = 0.0, mu_star = 0.0, Pr_star = kPrCpg, h_r = h_e;
        if (!evalState(false, rho_star, mu_star, Pr_star, h_r)) { return 0.0; }

        const double Re_lam = rho_star * u_e * s / mu_star;
        if (Re_lam >= kTransitionRe)
        {
            // Re-evaluate using turbulent recovery factor and turbulent Stanton number
            if (!evalState(true, rho_star, mu_star, Pr_star, h_r)) { return 0.0; }
            return stantonHeatFlux(rho_star, mu_star, Pr_star, u_e, s, h_r, h_w, true);
        }

        return stantonHeatFlux(rho_star, mu_star, Pr_star, u_e, s, h_r, h_w, false);
    }

    // Computes calorically perfect gas (CPG) reference-temperature heat flux
    // (W/m^2) for M < 5.0 while the oblique shock remains attached.
    double cpgRefTempFlux(const ObliqueShockState& shock, double s)
    {
        if (!shock.attached || shock.P <= 0.0 || shock.T <= 0.0 || shock.V <= 0.0)
        {
            return 0.0;
        }

        const double cp = gamma_cpg * Rair / (gamma_cpg - 1.0);
        const double u_e = shock.V;
        const double h_e = shock.h;
        const double h_w = cp * kColdWallTemp;

        // First evaluate laminar reference temperature state
        const double r_lam = sqrt(kPrCpg);
        const double h_r_lam = h_e + r_lam * 0.5 * u_e * u_e;
        const double T_star_lam = (h_e + 0.5 * (h_w - h_e) + 0.22 * (h_r_lam - h_e)) / cp;
        const double rho_star_lam = shock.P / (Rair * T_star_lam);
        const double mu_star_lam = sutherlandViscosity(T_star_lam);
        const double Re_lam = rho_star_lam * u_e * s / mu_star_lam;

        if (Re_lam >= kTransitionRe)
        {
            const double r_turb = cbrt(kPrCpg);
            const double h_r_turb = h_e + r_turb * 0.5 * u_e * u_e;
            const double T_star_turb = (h_e + 0.5 * (h_w - h_e) + 0.22 * (h_r_turb - h_e)) / cp;
            const double rho_star_turb = shock.P / (Rair * T_star_turb);
            const double mu_star_turb = sutherlandViscosity(T_star_turb);
            return stantonHeatFlux(rho_star_turb, mu_star_turb, kPrCpg, u_e, s, h_r_turb, h_w, true);
        }

        return stantonHeatFlux(rho_star_lam, mu_star_lam, kPrCpg, u_e, s, h_r_lam, h_w, false);
    }
} // namespace

static double stagnationPressure(const NormalShockState& shock)
{
    return shock.P * pow(1.0 + 0.5 * (shock.gamma - 1.0) * shock.M * shock.M,
                         shock.gamma / (shock.gamma - 1.0));
}

vector<double> heating(const vector<vector<double>>& history, double rnose, ostream& pesst)
{
    const double T_w = kColdWallTemp; // cold wall assumption
    const double mu_w = sutherlandViscosity(T_w);

    double peak = 0.0;
    double peak_time = 0.0;
    double heat_load = 0.0;
    double prev_q = 0.0;
    double prev_t = 0.0;
    bool first = true;
    NormalShockState shock{};
    double rho_e = 0.0;
    double FayRiddell = 0.0;

    pesst << " Time(s)     rho(kg/m3)    Pe (N/m2)    V (m/s)     qdot(W/m2)        J (J/m2)\n"
          << setprecision(12);

    for (const auto& state : history)
    {
        const double t = state[0];
        const double V = state[1];
        const double h = state[3];

        const vector<double> atmosphere = std_atmosphere(h < 0.0 ? 0.0 : h, 0.0);
        const double P_inf = atmosphere[0];
        const double rho_inf = atmosphere[3];
        const double M = V / atmosphere[5];

        // Normal shock updates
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

            // Constant when shock is not updated
            FayRiddell = 0.763 * pow(Pr_e, -0.6) * pow(rho_w * mu_w, 0.1) *
                         pow(rho_e * mu_e, 0.4) * (h_e - h_w);
        }

        // Stagnation point heating
        double q = 0.0;
        if (shock.lastT >= 0.0 && M >= 5.0)
        {
            // Stagnation point heating with Fay-Riddell
            const double pressureDrop = max(P_e - P_inf, 0.0);
            const double grad_u_e = sqrt(2.0 * pressureDrop / rho_e) / rnose;
            q = FayRiddell * sqrt(grad_u_e);
        }
        else if (M >= 1.2)
        {
            // Stagnation point heating with Sutton-Graves
            q = 1.74153e-4 * sqrt(rho_inf / rnose) * pow(V, 3);
        }

        if (first || q > peak)
        {
            peak = q;
            peak_time = t;
        }
        if (!first) { heat_load += 0.5 * (prev_q + q) * (t - prev_t); }
        pesst << t << ' ' << rho_inf << ' ' << P_e << ' ' << V << ' ' << q << ' ' << heat_load << '\n';
        prev_q = q;
        prev_t = t;
        first = false;
    }

    return {peak, peak_time, heat_load};
}

double runningLengthAtRefPoint(int type, double rnose)
{
    if (type == 1)
    {
        // Elliptic cone: add spherical-cap nose arc length to the cone-frustum
        // running length interpolated at X = 0.875 m from Phase 3 Data.xlsx.
        const double s_nose = rnose * (0.5 * kPi - kEllipticSideAngleRad);
        return kEllipticConeSCone + s_nose;
    }

    // Bi-parabolic conoid: top-edge nodal data already starts at X = 0, s = 0.
    return kBiParaS;
}

vector<double> refTempHeating(const vector<vector<double>>& history,
                              int type,
                              double AoA,
                              double rnose,
                              ostream& pesst)
{
    const double theta_deg = effectiveDeflectionDeg(type, AoA);
    const double s = runningLengthAtRefPoint(type, rnose);

    double peak = 0.0;
    double peak_time = 0.0;
    double heat_load = 0.0;
    double prev_q = 0.0;
    double prev_t = 0.0;
    bool first = true;

    ObliqueShockState shock{};
    double cached_eq_q = 0.0;

    pesst << " Time(s)     rho(kg/m3)    Pe (N/m2)    V (m/s)     qdot(W/m2)        J (J/m2)\n"
          << setprecision(12);

    for (const auto& state : history)
    {
        const double t = state[0];
        const double V = state[1];
        const double h = state[3];

        const vector<double> atmosphere = std_atmosphere(h < 0.0 ? 0.0 : h, 0.0);
        const double P_inf = atmosphere[0];
        const double T_inf = atmosphere[1];
        const double rho_inf = atmosphere[3];
        const double M = V / atmosphere[5];

        // Update post-oblique-shock boundary-layer edge state
        const double prevShockT = shock.lastT;
        updateObliqueShock(P_inf, T_inf, rho_inf, V, M, theta_deg, t, shock);

        double q = 0.0;
        if (M >= 5.0)
        {
            // Refresh equilibrium reference-enthalpy flux whenever the shock updates
            if (shock.lastT >= 0.0 && shock.lastT != prevShockT)
            {
                cached_eq_q = equilibriumRefEnthalpyFlux(shock, s);
            }
            q = shock.attached ? cached_eq_q : 0.0;
        }
        else if (M >= kMinRefTempMach && shock.attached)
        {
            // Calorically perfect gas reference-temperature heating while shock is attached
            q = cpgRefTempFlux(shock, s);
        }
        // Below shock detachment or M < 1.2, q stays 0.0 while simulation marches to ground.

        if (first || q > peak)
        {
            peak = q;
            peak_time = t;
        }
        if (!first)
        {
            heat_load += 0.5 * (prev_q + q) * (t - prev_t);
        }

        // Write PESST-FD short format using local edge pressure shock.P
        pesst << t << ' ' << rho_inf << ' ' << shock.P << ' ' << V << ' ' << q << ' ' << heat_load << '\n';
        prev_q = q;
        prev_t = t;
        first = false;
    }

    return {peak, peak_time, heat_load};
}