//
//  Sources.cpp
//  DRAGON/Source/Sources
//
//  Created by Bobbie Markwick on 04/09/2026.
//

#include "Sources.hpp"

#include <cmath> //For pow

using namespace DRAGON;
using namespace DRAGON::Source;


vec3 UniformGravity::force(const PrimitiveState& w) const {
    return w.rho * g;
}

double PowerCooling::energy(const PrimitiveState &w) const {
    double n = w.rho;
    double T = w.p / n;
    
    return -n*n * lambda0 * std::pow(T/T0, alpha);
}
