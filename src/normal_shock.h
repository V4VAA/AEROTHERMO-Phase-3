#pragma once

constexpr double gamma_cpg = 1.4;
constexpr double Rair = 287.0;

struct NormalShockState
{
    double P;
    double T;
    double rho;
    double V;
    double M;
    double a;
    double epsilon;
    double gamma;
    double h; //Static enthalpy in J/kg.
    double lastT = -1.0; //Time of the last valid equilibrium solve.
};

void updateNormalShock(double P, double T, double rho, double V, double M, double t, NormalShockState& shock);
