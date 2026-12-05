#pragma once

// Holds post-oblique-shock (boundary-layer edge) gas properties.
// Mirrors NormalShockState in normal_shock.h, adding transport properties
// (mu, Pr), shock wave angle (beta), and an attachment flag for reference
// temperature heating calculations.
struct ObliqueShockState
{
    double P = 0.0;        // Post-shock static pressure (Pa)
    double T = 0.0;        // Post-shock static temperature (K)
    double rho = 0.0;      // Post-shock density (kg/m^3)
    double V = 0.0;        // Post-shock velocity magnitude (m/s)
    double M = 0.0;        // Post-shock Mach number (-)
    double a = 0.0;        // Post-shock speed of sound (m/s)
    double gamma = 1.4;    // Post-shock ratio of specific heats (-)
    double h = 0.0;        // Post-shock static enthalpy (J/kg)
    double mu = 0.0;       // Post-shock dynamic viscosity (Pa*s)
    double Pr = 0.71;      // Post-shock Prandtl number (-)
    double beta = 0.0;     // Oblique shock wave angle (deg)
    bool attached = false; // True if an attached oblique shock solution exists
    double lastT = -1.0;   // Time (s) of last equilibrium solve (-1.0 if CPG)
};

// Computes the effective flow deflection angle (degrees) at X = 0.875 m:
//   type == 1 (Elliptic Cone, side edge): delta_c2 = 40.6 deg, Z = 0 plane
//   type == 2 (Bi-Parabolic, top edge):   delta_c1 = 30.0 deg, pitched away by AoA
// AoA_rad is angle of attack in radians.
double effectiveDeflectionDeg(int type, double AoA_rad);

// Updates `shock` in-place given freestream P (Pa), T (K), rho (kg/m^3),
// V (m/s), Mach number M, effective deflection angle theta_deg (degrees),
// and simulation time t (s).
// Uses EquilFlow equilibrium air for M >= 5.0 (updated every ~1 s) and CPG
// theta-beta-M relations for M < 5.0.
void updateObliqueShock(double P, double T, double rho, double V, double M,
                        double theta_deg, double t, ObliqueShockState& shock);