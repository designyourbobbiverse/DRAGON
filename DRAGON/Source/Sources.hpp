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
        
    PowerCooling(double lambda_, double alpha_, double T_): lambda0(lambda_), alpha(alpha_), T0(T_) {}
    PowerCooling(double lambda_, double alpha_, double T_, double Tf): lambda0(lambda_), alpha(alpha_), T0(T_), T_floor(Tf) {}
    double energy(const PrimitiveState& w) const override;
    
    bool isStiff() const override { return true; }
    ConservativeState integrate(double dt, const PrimitiveState& w0) const override;
};

}


#endif
