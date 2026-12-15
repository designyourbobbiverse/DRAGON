//
//  Sources.cpp
//  DRAGON/Source/Sources
//
//  Created by Bobbie Markwick on 04/09/2026.
//

#include "Sources.hpp"

#include <cmath>        //For std::pow, std::exp
#include <algorithm>    //For std::max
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
    double T1 = w0.p / w0.rho, T2;
    if(T1 < T_floor) return ConservativeState{}; //Already below floor, no cooling
    
    //Exact Solution tractably exists, so use it
    double tau = T0 / ((_gamma-1) * w0.rho * lambda0);
    ConservativeState dU{};
    
    if (std::abs(alpha-1) < 1e-8) {
        T2 = T1 * std::exp(-dt / tau);
        T2 = std::max(T_floor, T2);
    } else if (alpha > 1) {
        T2 = T0 * std::pow(std::pow(T1/T0, 1-alpha) + (alpha-1) * dt/tau, 1/(1-alpha));
        T2 = std::max(T_floor, T2);
    } else {
        double _T = std::pow(T1/T0, 1-alpha) - (1-alpha) * dt/tau;
        if (_T > 0) { //Might be negative if dt is large enough
            T2 = T0 * std::pow(_T, 1/(1-alpha));
            T2 = std::max(T_floor, T2);
        } else { T2 = T_floor; }
    }
    
    dU.E = w0.rho * std::min(T2-T1, 0.0) / (_gamma-1);
    
    return dU;
}

