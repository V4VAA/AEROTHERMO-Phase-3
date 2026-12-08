#pragma once

#include <string>

struct ObliqueShockState
{
    double P; 
    double T; 
    double rho; 
    double V; 
    double M; 
    double a; 
    double gamma; 
    double h; 
    double mu; 
    double Pr; 
    double beta;
    bool attached = false;
    double lastT = -1.0;
};

double effectiveDeflectionDeg(int type, double AoA_rad);
void updateObliqueShock(double P, double T, double rho, double V, double M, double theta_deg, double t, const std::string& caseName, ObliqueShockState& shock);
