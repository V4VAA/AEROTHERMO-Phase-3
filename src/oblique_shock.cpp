#include "oblique_shock.h"

#include <cmath>
#include "EquilFlow.h"
#include "normal_shock.h"

using namespace std;

namespace
{
    constexpr double kPi = 3.14159265358979323846;
    constexpr double kDegToRad = kPi / 180.0;
    constexpr double kRadToDeg = 180.0 / kPi;
    constexpr double kPrCpg = 0.71; // Standard CPG Prandtl number for air

    // Local edge half-angles at X = 0.875 m verified from Phase 3 Data.xlsx
    constexpr double kEllipticSideAngleDeg = 40.6;
    constexpr double kBiParaTopAngleDeg = 30.0;

    // Sutherland's dynamic viscosity law for air (Pa*s), matching heating.cpp
    double sutherlandViscosity(double T)
    {
        return 1.458e-6 * pow(T, 1.5) / (T + 110.4);
    }

    // Evaluates deflection angle theta (rad) from the CPG theta-beta-M relation
    double thetaFromBeta(double M, double beta_rad)
    {
        const double sin_b = sin(beta_rad);
        const double M2 = M * M;
        const double numerator = 2.0 * (M2 * sin_b * sin_b - 1.0);
        const double denominator = tan(beta_rad) * (M2 * (gamma_cpg + cos(2.0 * beta_rad)) + 2.0);
        return atan(numerator / denominator);
    }

    // Analytically computes beta_max (rad), the shock angle corresponding to
    // the maximum attached deflection angle theta_max for CPG flow at Mach M > 1.
    double maxDeflectionBeta(double M)
    {
        const double M2 = M * M;
        const double M4 = M2 * M2;
        const double gp1 = gamma_cpg + 1.0;
        const double gm1 = gamma_cpg - 1.0;

        const double disc = sqrt(gp1 * (1.0 + 0.5 * gm1 * M2 + (gp1 / 16.0) * M4));
        double sin2_beta_max = (0.25 * gp1 * M2 - 1.0 + disc) / (gamma_cpg * M2);

        // Guard against floating-point roundoff slightly outside [0, 1]
        if (sin2_beta_max > 1.0) { sin2_beta_max = 1.0; }
        if (sin2_beta_max < 0.0) { sin2_beta_max = 0.0; }

        return asin(sqrt(sin2_beta_max));
    }

    // Solves CPG theta-beta-M for the weak oblique shock angle beta (rad)
    // via bisection on [Mach angle, beta_max]. Returns false if detached.
    bool solveWeakShockBeta(double M, double theta_rad, double& beta_rad)
    {
        if (M <= 1.0) { return false; }

        const double beta_min = asin(1.0 / M);
        const double beta_max = maxDeflectionBeta(M);
        const double theta_max = thetaFromBeta(M, beta_max);

        if (theta_rad > theta_max) { return false; }

        // theta(beta) increases monotonically from 0 to theta_max on [beta_min, beta_max]
        double lo = beta_min;
        double hi = beta_max;
        for (int iter = 0; iter < 60; ++iter)
        {
            const double mid = 0.5 * (lo + hi);
            if (thetaFromBeta(M, mid) < theta_rad)
            {
                lo = mid;
            }
            else
            {
                hi = mid;
            }
        }

        beta_rad = 0.5 * (lo + hi);
        return true;
    }

    // Fallback CPG freestream state (used when shock is detached, subsonic,
    // or flow deflection is non-compressive).
    ObliqueShockState makeFreestreamState(double P, double T, double rho, double V,
                                          double M, bool attached_flag)
    {
        const double a = sqrt(gamma_cpg * Rair * T);
        const double cp = gamma_cpg * Rair / (gamma_cpg - 1.0);
        const double mu = sutherlandViscosity(T);
        const double mach_angle_deg = (M > 1.0) ? asin(1.0 / M) * kRadToDeg : 90.0;

        return {P, T, rho, V, M, a, gamma_cpg, cp * T, mu, kPrCpg,
                mach_angle_deg, attached_flag, -1.0};
    }
} // namespace

double effectiveDeflectionDeg(int type, double AoA_rad)
{
    if (type == 1)
    {
        // Elliptic cone side edge lies in the Z = 0 plane; pitching by AoA in X-Z
        // gives sin(theta_eff) = cos(AoA) * sin(delta_c2). Equals 40.6 deg at AoA = 0.
        const double sin_theta = cos(AoA_rad) * sin(kEllipticSideAngleDeg * kDegToRad);
        return asin(sin_theta) * kRadToDeg;
    }

    // Bi-parabolic conoid top edge (delta_c1 = 30 deg) is pitched away from V_inf
    // by positive AoA, giving theta_eff = delta_c1 - AoA (12.0 deg at AoA = 18 deg).
    return kBiParaTopAngleDeg - AoA_rad * kRadToDeg;
}

void updateObliqueShock(double P, double T, double rho, double V, double M,
                        double theta_deg, double t, ObliqueShockState& shock)
{
    // Non-positive deflection angle means the surface is aligned with or expanding
    // away from the freestream rather than forming a compressive oblique shock.
    if (theta_deg <= 0.0)
    {
        shock = makeFreestreamState(P, T, rho, V, M, false);
        return;
    }

    // -------------------------------------------------------------------------
    // Equilibrium Gas Regime (M >= 5.0): solve via EquilFlow library
    // -------------------------------------------------------------------------
    if (M >= 5.0)
    {
        // Update on the first equilibrium step or once >= 1.0 s has elapsed
        // since the previous equilibrium solve to keep runtime fast.
        const bool should_update = (shock.lastT < 0.0) || ((t - shock.lastT) >= 1.0 - 1e-8);
        if (should_update)
        {
            EquilFlow air("E10");
            air.ObliqueShock(P, T, V, theta_deg, 0.0);
            const auto& mix = air.mix;

            const bool valid = isfinite(mix.P) && isfinite(mix.T) && isfinite(mix.rho) &&
                               isfinite(mix.U2) && isfinite(mix.gamma) && isfinite(mix.h) &&
                               isfinite(mix.Beta) &&
                               (mix.P > 0.0) && (mix.T > 0.0) && (mix.rho > 0.0) &&
                               (mix.U2 > 0.0) && (mix.gamma > 1.0) &&
                               (mix.Beta > theta_deg) && (mix.Beta < 90.0);

            if (valid)
            {
                const double a2 = sqrt(mix.gamma * mix.P / mix.rho);
                const double mu2 = (isfinite(mix.mu) && mix.mu > 0.0) ? mix.mu : sutherlandViscosity(mix.T);
                const double Pr2 = (isfinite(mix.Pr) && mix.Pr > 0.0) ? mix.Pr : kPrCpg;

                shock = {
                    mix.P,
                    mix.T,
                    mix.rho,
                    mix.U2,
                    mix.U2 / a2,
                    a2,
                    mix.gamma,
                    1000.0 * mix.h, // Convert kJ/kg from EquilFlow to J/kg
                    mu2,
                    Pr2,
                    mix.Beta,
                    true,
                    t
                };
            }
            else
            {
                // Equilibrium oblique shock detached or did not converge
                shock = makeFreestreamState(P, T, rho, V, M, false);
                shock.lastT = t;
            }
        }
        return;
    }

    // -------------------------------------------------------------------------
    // Calorically Perfect Gas Regime (M < 5.0): theta-beta-M relations
    // -------------------------------------------------------------------------
    const double theta_rad = theta_deg * kDegToRad;
    double beta_rad = 0.0;

    if (!solveWeakShockBeta(M, theta_rad, beta_rad))
    {
        shock = makeFreestreamState(P, T, rho, V, M, false);
        return;
    }

    const double Mn1 = M * sin(beta_rad);
    const double Mn1_sq = Mn1 * Mn1;

    const double P_ratio = 1.0 + (2.0 * gamma_cpg / (gamma_cpg + 1.0)) * (Mn1_sq - 1.0);
    const double rho_ratio = ((gamma_cpg + 1.0) * Mn1_sq) / ((gamma_cpg - 1.0) * Mn1_sq + 2.0);
    const double T_ratio = P_ratio / rho_ratio;

    const double P2 = P * P_ratio;
    const double rho2 = rho * rho_ratio;
    const double T2 = T * T_ratio;

    const double Mn2 = sqrt((1.0 + 0.5 * (gamma_cpg - 1.0) * Mn1_sq) /
                            (gamma_cpg * Mn1_sq - 0.5 * (gamma_cpg - 1.0)));
    const double M2 = Mn2 / sin(beta_rad - theta_rad);

    const double a2 = sqrt(gamma_cpg * Rair * T2);
    const double V2 = M2 * a2;
    const double cp = gamma_cpg * Rair / (gamma_cpg - 1.0);
    const double h2 = cp * T2;
    const double mu2 = sutherlandViscosity(T2);

    shock = {
        P2,
        T2,
        rho2,
        V2,
        M2,
        a2,
        gamma_cpg,
        h2,
        mu2,
        kPrCpg,
        beta_rad * kRadToDeg,
        true,
        -1.0 // Indicates CPG solve (not cached equilibrium)
    };
}