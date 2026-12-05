#pragma once

#include <vector>

//AoA is in radians. Epsilon is the freestream to post-shock density ratio.
std::vector<double> aerodynamics(int type, double epsilon, double AoA);
