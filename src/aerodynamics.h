#pragma once

struct AerodynamicCoefficients
{
    double CL;
    double CD;
};

// AoA is in radians. Epsilon is the freestream to post-shock density ratio.
AerodynamicCoefficients aerodynamics(int type, double epsilon, double AoA);
