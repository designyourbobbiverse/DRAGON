//
//  Sources.cpp
//  DRAGON/Source/Sources
//
//  Created by Bobbie Markwick on 04/09/2026.
//

#include "Sources.hpp"

#include <cmath>        //For pow
#include "Constants.h"  //For _gamma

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

ConservativeState PowerCooling::integrate(double dt, const PrimitiveState& w0) const {
    double T = w0.p / w0.rho;
    if(T < T_floor) return ConservativeState{}; //Already below floor, no cooling
    
    auto dU = SourceTerm::integrate(dt, w0);
    //TODO: Replace with exact solution
    
    //Floor Temperature Check
    T = (w0.p + dU.E * (_gamma-1)) / w0.rho;
    if(T < T_floor)  dU.E += (T_floor - T) * w0.rho / (_gamma-1);
    
    return dU;
}

