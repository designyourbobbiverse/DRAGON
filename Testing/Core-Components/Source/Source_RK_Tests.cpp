//
//  Source_RK_Tests.cpp
//  DRAGON/Testing/Core-Components/Source
//
//  Created by Bobbie Markwick on 12/12/2026.
//

#include "Testing.hpp"
#include "Source/Source.hpp"
#include "Source/Sources.hpp"


#include "Config.h"
#include <cstdlib>  //For rand()
#include <iostream> //For std::cout

using namespace DRAGON_Test;
using namespace Config;

//MARK: Constant Source
class ConstSource: public Source::SourceTerm{
public:
    ConservativeState S;
    ConservativeState source_density(const PrimitiveState &w) const override { return S; }
    ConstSource(double rho, double vx, double vy, double vz, double E){
        S.rho = rho;
        S.mom = {rho*vx, rho*vy, rho*vz};
        S.E = E;
    }
};
void DRAGON_Test::verify_source_rk2_const(){
    for(int i=0; i<10; i++){
        ConstSource S((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        double dt = (rand()%2000001)*1e-3;
        
        PrimitiveState w = make_state((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        
        expect_close(S.rk2(dt, w), S.S*dt);
    }
}
void DRAGON_Test::verify_source_rk4_const(){
    for(int i=0; i<10; i++){
        ConstSource S((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        double dt = (rand()%2000001)*1e-3;
        
        PrimitiveState w = make_state((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        
        expect_close(S.rk4(dt, w), S.S*dt);
    }
}

//MARK: Zero Source
void DRAGON_Test::verify_source_rk2_zero(){
    for(int i=0; i<10; i++){
        ConstSource S((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        PrimitiveState w = make_state((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        
        auto d = S.rk2(0, w);
        assert(d.rho == 0);
        assert(d.mom.x ==0 && d.mom.y ==0 && d.mom.z ==0);
        assert(d.E == 0);
    }
}

void DRAGON_Test::verify_source_rk4_zero(){
    for(int i=0; i<10; i++){
        ConstSource S((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        PrimitiveState w = make_state((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        
        auto d = S.rk4(0, w);
        assert(d.rho == 0);
        assert(d.mom.x ==0 && d.mom.y ==0 && d.mom.z ==0);
        assert(d.E == 0);
    }
}
//MARK: Uniform Gravity (Exact)
void DRAGON_Test::verify_source_rk2_gravity(){
    PrimitiveState w0 = make_state(1, 2, 3, 4, 5);
    Source::UniformGravity g(1,2,3);
    
    auto du = g.rk2(1.0, w0);
    expect_close(du.mom, g.g);
    assert(approx(du.E, w0.v*g.g + 0.5*g.g*g.g));
    
    PrimitiveState w = w0 + du;
    expect_close(w.v, w0.v+g.g);
    assert(approx(w.p, w0.p));
}
void DRAGON_Test::verify_source_rk4_gravity(){
    PrimitiveState w0 = make_state(1, 2, 3, 4, 5);
    Source::UniformGravity g(1,2,3);
    
    auto du = g.rk4(1.0, w0);
    expect_close(du.mom, g.g);
    assert(approx(du.E, w0.v*g.g + 0.5*g.g*g.g));
    
    PrimitiveState w = w0 + du;
    expect_close(w.v, w0.v+g.g);
    assert(approx(w.p, w0.p));
}


//MARK: Proportional Mass Injection (order test)
class PropMass: public Source::MassSource{
public:
    double alpha;
    PropMass(double a): alpha(a) {}
    double density(const PrimitiveState& w)  const override { return alpha * w.rho; }
};
void DRAGON_Test::verify_source_rk2_mass_inject(){
    double alpha = 3.14, dt = 0.1, x = alpha*dt;
    PrimitiveState w0 = make_state(1, 2, 3, 4, 5);
    PrimitiveState w = w0 + PropMass(alpha).rk2(dt, w0);
    expect_close(w.v, w0.v);
    assert(approx(w.p/w.rho, w0.p/w0.rho));
    double expected = 1 + x + x*x/2.0;
    assert(approx(expected, w.rho));
}
void DRAGON_Test::verify_source_rk4_mass_inject(){
    double alpha = 3.14, dt = 0.1, x = alpha*dt;
    PrimitiveState w0 = make_state(1, 2, 3, 4, 5);
    PrimitiveState w = w0 + PropMass(alpha).rk4(dt, w0);
    expect_close(w.v, w0.v);
    assert(approx(w.p/w.rho, w0.p/w0.rho));
    double expected = 1 + x + pow(x,2)/2.0 + pow(x,3)/6.0 + pow(x,4)/24.0;
    assert(approx(expected, w.rho));
}


