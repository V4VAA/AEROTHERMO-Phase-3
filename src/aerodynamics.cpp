#include "aerodynamics.h"

#include <cmath>
#include "EquilFlow.h"

using namespace std;

AerodynamicCoefficients aerodynamics(int type, double epsilon, double AoA)
{
    if (type == 1)
    {
        EquilFlow aero("E10");
        aero.AeroEllipsoid(epsilon, AoA);
        return {aero.CL, aero.CD};
    }

    constexpr double pi = 3.14159265358979323846;
    constexpr double delta_c = 30.0 * pi / 180.0;
    constexpr double A = 0.553279;

    // The forces returned by this function are off...
    // EquilFlow aero("E10");
    // aero.BiParaAero(1.75, 1.2, epsilon, 30.0, AoA * 180.0 / pi);

    const double Cp_max = 2.0 - epsilon;
    const double scale = 1.5 * Cp_max * A;

    const double CD = scale * cos(AoA) * (pow(sin(delta_c), 2) * pow(cos(AoA), 2) + 3.0 * pow(cos(delta_c), 2) * pow(sin(AoA), 2));
    const double CL = scale * sin(AoA) * (pow(cos(delta_c), 2) * (pow(cos(AoA), 2) - pow(sin(delta_c), 2)) + pow(cos(AoA), 2) * (pow(cos(delta_c), 2) - pow(sin(delta_c), 2)));
    
    return {CL, CD};
}
