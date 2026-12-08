#pragma once
#include <iosfwd>
#include <string>
#include <vector>

// peak heat flux in W/m^2, time of peak in s, heat load in J/m^2
std::vector<double> heating(const std::vector<std::vector<double>>& history, double rnose, std::ostream& pesst);
std::vector<double> refTempHeating(const std::vector<std::vector<double>>& history, int type, double AoA, double rnose,
                                   const std::string& caseName, std::ostream& pesst);
