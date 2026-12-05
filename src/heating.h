#pragma once

#include <iosfwd>
#include <vector>

// Computes stagnation-point heating (Fay-Riddell for M >= 5, Sutton-Graves for
// 1.2 <= M < 5, zero below M = 1.2) and writes PESST-FD short-format data.
// Returns {peak heat flux (W/m^2), time of peak (s), total heat load (J/m^2)}.
std::vector<double> heating(const std::vector<std::vector<double>>& history,
                            double rnose,
                            std::ostream& pesst);

// Returns the surface running length s (m) from the stagnation point to
// X = 0.875 m based on Phase 3 Data.xlsx nodal data.
double runningLengthAtRefPoint(int type, double rnose);

// Computes non-stagnation aerodynamic heating at X = 0.875 m using Eckert's
// reference enthalpy/temperature method and writes PESST-FD short-format data.
//   type: 1 = Elliptic Cone (side edge), 2 = Bi-Parabolic Conoid (top edge)
//   AoA:  angle of attack in radians
//   rnose: effective nose radius in metres
// Returns {peak heat flux (W/m^2), time of peak (s), total heat load (J/m^2)}.
std::vector<double> refTempHeating(const std::vector<std::vector<double>>& history,
                                   int type,
                                   double AoA,
                                   double rnose,
                                   std::ostream& pesst);