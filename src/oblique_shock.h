#pragma once

#include <string>

struct ObliqueShockState
{
    double P, T, rho, V, M, a, gamma, h, mu, Pr, beta;
    bool attached = false;
    double lastT = -1.0;
};

double effectiveDeflectionDeg(int type, double AoA_rad);
void updateObliqueShock(double P, double T, double rho, double V, double M, double theta_deg, double t,
                        const std::string& caseName, ObliqueShockState& shock);
