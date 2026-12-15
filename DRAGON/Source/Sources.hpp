//
//  Sources.hpp
//  DRAGON/Source
//  User-Facing Header file
//
//  Created by Bobbie Markwick on 22/09/2026.
//

#ifndef UniformGravity_hpp
#define UniformGravity_hpp


#include "Source/Source.hpp"

#include <stdexcept>      //For error handling

namespace DRAGON::Source{

//Uniform Gravity g
class UniformGravity: public MomentumSource {
public:
    vec3 g; //Acceleration due to gravity
    UniformGravity(vec3 g_): g(g_) {}
    UniformGravity(double gx, double gy, double gz): g({gx, gy, gz}) {}

    vec3 force(const PrimitiveState& w) const override;
};

//Provides a cooling term  -rho^2 * lambda0 * (T/T0)^alpha
class PowerCooling: public EnergySource {
public:
    double lambda0, alpha; //Coefficient, Exponent
    double T0; //Reference Temperature, in computational units (k=1)
    double T_floor = 0; //Floor Temperature, cooling shuts off if T < T_floor
        
    PowerCooling(double lambda_, double a_, double T_): lambda0(lambda_), alpha(a_), T0(T_) {
        if(lambda_ < 0) throw std::runtime_error("PowerCooling: Lambda0 cannot be negative!");
        if(T0 <= 0) throw std::runtime_error("PowerCooling: T0 must be positive!");
    }
    PowerCooling(double lambda_, double a_, double T_, double Tf): PowerCooling(lambda_,a_,T_) {
        if(Tf < 0) throw std::runtime_error("PowerCooling: T_floor cannot be negative!");
        T_floor = Tf;
    }
    
    bool isStiff() const override { return true; }
    ConservativeState integrate(double dt, const PrimitiveState& w0) const override;
    double energy(const PrimitiveState& w) const override;
};

}


#endif
