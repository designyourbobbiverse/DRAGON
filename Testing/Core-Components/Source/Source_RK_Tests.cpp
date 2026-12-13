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
#include <cstdlib>      //For rand
#include <cmath>        //For pow
#include "Constants.h"  //For _gamma

using namespace DRAGON_Test;
using namespace Config;


double order2(double h) { return 1 + h + h*h/2; }
double order4(double h) { return 1 + h + h*h/2 + h*h*h/6 + h*h*h*h/24; }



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
    double alpha = (rand()%1000001)*1e-3, dt = (rand()%1000001)*1e-3;
    PrimitiveState w0 = make_state(1, 2, 3, 4, 5);
    PrimitiveState w = w0 + PropMass(alpha).rk2(dt, w0);
    expect_close(w.v, w0.v);
    assert(approx(w.p/w.rho, w0.p/w0.rho));
    assert(approx(order2(alpha*dt), w.rho));
}
void DRAGON_Test::verify_source_rk4_mass_inject(){
    double alpha = (rand()%1000001)*1e-3, dt = (rand()%1000001)*1e-3;
    PrimitiveState w0 = make_state(1, 2, 3, 4, 5);
    PrimitiveState w = w0 + PropMass(alpha).rk4(dt, w0);
    expect_close(w.v, w0.v);
    assert(approx(w.p/w.rho, w0.p/w0.rho));
    assert(approx(order4(alpha*dt), w.rho));
}


//MARK: Drag Test
//Tests Nonlinear effects
class Drag : public Source::MomentumSource {
public:
    double k;
    explicit Drag(double k_) : k(k_) {}
    vec3 force(const PrimitiveState& w) const override { return -k * w.rho * w.v; }
};


void DRAGON_Test::verify_source_rk2_drag(){
    const double dt = 0.1, k = 2;
    const double R = order2(-k*dt), D = std::pow(k*dt,4) / 8;
    const Drag drag(k);
    
    PrimitiveState w0 = make_state(1.3, 0.6, -0.48, 0.64, 10);
    #ifdef MHD
    w0.B = {0.3, 0.5, -0.2};
    #endif
    PrimitiveState w = w0;
    
    for (int n = 1; n <= 100; n++) {
        const vec3 v_exp = w.v*R;
        const double p_exp = w.p - (_gamma - 1) * w.rho * (w.v * w.v) * D;
        
        const ConservativeState dU = drag.rk2(dt, w);
        assert(dU.rho == 0);
        #ifdef MHD
        assert(dU.B.x == 0 && dU.B.y == 0 && dU.B.z == 0);
        #endif
        w += dU;

        expect_close(w.v, v_exp);
        assert(approx(w.p, p_exp));
        
    }
}
void DRAGON_Test::verify_source_rk4_drag(){
    const double dt = 0.1, k = 2;
    const double R = order4(-k*dt), D = std::pow(k*dt,5) * (k*dt + 6) * (k*k*dt*dt - 2*k*dt + 4) / 1152;
    const Drag drag(k);
    
    PrimitiveState w0 = make_state(1.3, 0.6, -0.48, 0.64, 10);
    #ifdef MHD
    w0.B = {0.3, 0.5, -0.2};
    #endif
    PrimitiveState w = w0;
    
    for (int n = 1; n <= 100; n++) {
        const vec3 v_exp = w.v*R;
        const double p_exp = w.p - (_gamma - 1) * w.rho * (w.v * w.v) * D;
        
        const ConservativeState dU = drag.rk4(dt, w);
        assert(dU.rho == 0);
        #ifdef MHD
        assert(dU.B.x == 0 && dU.B.y == 0 && dU.B.z == 0);
        #endif
        w += dU;

        expect_close(w.v, v_exp);
        assert(approx(w.p, p_exp));
        
    }
}
