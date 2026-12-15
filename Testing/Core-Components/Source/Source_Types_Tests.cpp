//
//  Source_Tests.cpp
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

#include "Constants.h"  //For _gamma
#include <cmath>        //For pow, log
#include <algorithm>    //For max

using namespace DRAGON_Test;
using namespace Config;

void DRAGON_Test::verify_sources(bool output){
    std::cout << "Source Terms: \n";
    std::cout << "- Energy Base: ";
    verify_source_energy();
    std::cout << "Passed\n";
    std::cout << "- Force Base: ";
    verify_source_force();
    verify_source_force_rest();
    std::cout << "Passed\n";
    std::cout << "- Mass Base: ";
    verify_source_mass();
    verify_source_mass_overrides();
    std::cout << "Passed\n";
    std::cout << "- Uniform Gravity: ";
    verify_source_uniform_gravity();
    std::cout << "Passed\n";
    std::cout << "- Power-Law Cooling: ";
    verify_source_power_cool_constructor();
    verify_source_power_cool();
    verify_source_power_cool_floor();
    verify_source_power_cool_analytic();
    std::cout << "Passed\n";
    std::cout << "All Source Term Tests Passed.\n\n";
}


//MARK: Energy Sources
class TestSrc_Energy: public Source::EnergySource {
public:
    double E;
    double energy(const PrimitiveState& w) const override {  return E; }
};
void DRAGON_Test::verify_source_energy(){
    TestSrc_Energy E;
    PrimitiveState w;
    for(int i=0; i<100; i++){
        w.rho = (rand()%2000001)*1e-3 - 1e3;
        w.p = (rand()%2000001)*1e-3 - 1e3;
        w.v = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};
        
        E.E = (rand()%2000001)*1e-3 - 1e3;
        auto S = E.source_density(w);
        assert(S.E == E.E);
        //Everything else should be zero
        assert(S.rho == 0);
        assert(S.mom.x == 0 && S.mom.y == 0 && S.mom.z == 0);
        #ifdef MHD
        assert(S.B.x == 0 && S.B.y == 0 && S.B.z == 0);
        #endif
    }
}

//MARK: Momentum Sources
class TestSrc_Force: public Source::MomentumSource {
public:
    vec3 f;
    vec3 force(const PrimitiveState& w) const override { return f; }
};
void DRAGON_Test::verify_source_force(){
    TestSrc_Force f;
    PrimitiveState w;
    for(int i=0; i<100; i++){
        w.rho = (rand()%2000001)*1e-3 - 1e3;
        w.p = (rand()%2000001)*1e-3 - 1e3;
        w.v = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};

        f.f = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};
        auto S = f.source_density(w);
        assert(S.mom.x == f.f.x && S.mom.y == f.f.y && S.mom.z == f.f.z);
        expect_close(S.E, f.f * w.v);
        
        //Everything else should be zero
        assert(S.rho == 0);
        #ifdef MHD
        assert(S.B.x == 0 && S.B.y == 0 && S.B.z == 0);
        #endif
    }
}
void DRAGON_Test::verify_source_force_rest(){
    TestSrc_Force f;
    PrimitiveState w;
    w.v = {0,0,0};
    for(int i=0; i<100; i++){
        w.rho = (rand()%2000001)*1e-3 - 1e3;
        w.p = (rand()%2000001)*1e-3 - 1e3;

        f.f = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};
        auto S = f.source_density(w);
        assert(S.mom.x == f.f.x && S.mom.y == f.f.y && S.mom.z == f.f.z);
        assert(S.E == 0);
    }
}

//MARK: Mass Sources
class TestSrc_Mass: public Source::MassSource {
public:
    double rho;
    double density(const PrimitiveState& w) const override {  return rho; }
};
void DRAGON_Test::verify_source_mass(){
    TestSrc_Mass s;
    PrimitiveState w;
    for(int i=0; i<100; i++){
        w.rho = (rand()%2000001)*1e-3 - 1e3;
        w.p = (rand()%2000001)*1e-3 - 1e3;
        w.v = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};
        double E = (w.p/((_gamma-1)*w.rho) + w.v*w.v/2);
        #ifdef MHD
        w.B = {0,0,0};
        #endif
        
        s.rho = (rand()%2000001)*1e-3 - 1e3;
        auto S = s.source_density(w);
        assert(S.rho == s.rho);
        expect_close(S.mom, s.rho * w.v);
        assert(approx(S.E, s.rho * E));
        //Sign Check
        if (s.rho<0) { assert(S.E <= 0); } else { assert(S.E >= 0); }
        
        //MHD Independence
        #ifdef MHD
        assert(S.B.x == 0 && S.B.y == 0 && S.B.z == 0);
        //Nonzero B gives identical result
        w.B = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};
        auto S2 = s.source_density(w);
        expect_close(S, S2);
        #endif
    }
}
class TestSrc_Mass_Overrides: public TestSrc_Mass {
public:
    vec3 v;
    vec3 velocity(const PrimitiveState& w) const override { return v; }
    double E;
    double thermal_energy(const PrimitiveState& w) const override { return E; }
};
void DRAGON_Test::verify_source_mass_overrides(){
    TestSrc_Mass_Overrides s;
    PrimitiveState w;
    for(int i=0; i<100; i++){
        w.rho = (rand()%2000001)*1e-3 - 1e3;
        w.p = (rand()%2000001)*1e-3 - 1e3;
        w.v = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};
        #ifdef MHD
        w.B = {0,0,0};
        #endif
        
        s.rho = (rand()%2000001)*1e-3 - 1e3;
        s.v = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};
        s.E = (rand()%1000001)*1e-3;

        auto S = s.source_density(w);
        
        assert(S.rho == s.rho);
        expect_close(S.mom, s.rho * s.v);
        assert(approx(S.E, s.rho * (s.E + s.v*s.v/2) ));
        //Sign Check
        if (s.rho<0) { assert(S.E <= 0); } else { assert(S.E >= 0); }
        
        //MHD Independence
        #ifdef MHD
        assert(S.B.x == 0 && S.B.y == 0 && S.B.z == 0);
        //Nonzero B gives identical result
        w.B = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};
        auto S2 = s.source_density(w);
        expect_close(S, S2);
        #endif
    }
}


//MARK: Uniform Gravity
void DRAGON_Test::verify_source_uniform_gravity(){
    PrimitiveState w;
    for(int i=0; i<100; i++){
        double gx = (rand()%2000001)*1e-3 - 1e3, gy = (rand()%2000001)*1e-3 - 1e3, gz = (rand()%2000001)*1e-3 - 1e3;
        vec3 g{gx, gy, gz};
        
        //Verify Constructor Identity
        auto gv = Source::UniformGravity(g);
        auto gd = Source::UniformGravity(gx, gy, gz);
        assert(gv.g.x == gd.g.x);
        assert(gv.g.y == gd.g.y);
        assert(gv.g.z == gd.g.z);
        
        for(int j=0; j<10; j++){
            w.rho = (rand()%2000001)*1e-3 - 1e3;
            w.v = {(rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3};
            w.p = (rand()%2000001)*1e-3 - 1e3;
            #ifdef MHD
            w.B = {(rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3};
            #endif

            auto f = gv.force(w);
            expect_close(w.rho * g, f);
        }
    }
    //Zero Test
    auto g = Source::UniformGravity(0,0,0);
    for(int i=0; i<100; i++){
        w.rho = (rand()%2000001)*1e-3 - 1e3;
        auto S = g.source_density(w);
        assert(S.rho == 0);
        assert(S.mom.x == 0 && S.mom.y == 0 && S.mom.z == 0);
        assert(S.E == 0);
        #ifdef MHD
        assert(S.B.x == 0 && S.B.y == 0 && S.B.z == 0);
        #endif
    }
}

//MARK: Power Law Cooling
void DRAGON_Test::verify_source_power_cool(){
    PrimitiveState w;
    for(int j=0; j<10; j++){
        w.rho = (rand()%1000001)*1e-3;
        w.v = {(rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3};
        w.p = (rand()%1000001)*1e-3;
        #ifdef MHD
        w.B = {(rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3};
        #endif
        
        for(int i=0; i<100; i++){
            double lambda0 = (rand()%1000001)*1e-3;
            double T0 = (rand()%1000001)*1e-3;
            double alpha = (rand()%2001)*0.01 - 10;

            auto s = Source::PowerCooling(lambda0, alpha, T0);
            assert(s.isStiff());
        
            double expected = - w.rho*w.rho * lambda0 * std::pow((w.p / w.rho)/T0, alpha);
            auto S = s.source_density(w);
            assert(approx(S.E,expected));
            
            //Energy Only
            assert(S.rho == 0);
            assert(S.mom.x == 0 && S.mom.y == 0 && S.mom.z == 0);
            //MHD Independence
            #ifdef MHD
            assert(S.B.x == 0 && S.B.y == 0 && S.B.z == 0);
            auto w0 = w; w0.B = {0,0,0};
            auto S2 = s.source_density(w0);
            expect_close(S, S2);
            #endif
        }
    }
}

void DRAGON_Test::verify_source_power_cool_constructor(){
    for(int i=0; i<100; i++){
        double lambda0 = (rand()%2000001)*1e-3-1e3;
        double T0 = (rand()%2000001)*1e-3-1e3;
        double alpha = (rand()%2001)*0.01 - 10;
        double Tf = (rand()%2000001)*1e-3-1e3;

        try{
            auto s = Source::PowerCooling(0, alpha, T0); //Zero cooling must be allowed
            assert(T0 > 0); //Instructor must throw if this is false
            assert(s.lambda0 == 0);
            assert(s.alpha == alpha);
            assert(s.T0 == T0);
            assert(s.T_floor == 0);
            
            auto s1 = Source::PowerCooling(lambda0, alpha, T0);
            assert(lambda0 >= 0); //Instructor must throw if this is false
            assert(s1.lambda0 == lambda0);
            assert(s1.alpha == alpha);
            assert(s1.T0 == T0);
            assert(s1.T_floor == 0);
            
            auto s2 = Source::PowerCooling(lambda0, alpha, T0, Tf);
            assert(Tf >= 0); //Instructor must throw if this is false
            assert(s2.lambda0 == lambda0);
            assert(s2.alpha == alpha);
            assert(s2.T0 == T0);
            assert(s2.T_floor == Tf);

        } catch(...){
            assert(lambda0 < 0 || T0 <= 0 || Tf < 0);
        }
    }
}


void DRAGON_Test::verify_source_power_cool_floor(){
    PrimitiveState w;
    for(int i=0; i<10; i++){
        w.rho = (rand()%1000001)*1e-3;
        w.v = {(rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3};
        w.p = (rand()%1000001)*1e-3;
       
        for(int j=0; j<100; j++){
            double lambda0 = (rand()%1000001)*1e-3;
            double T0 = (rand()%1000001)*1e-3;
            double Tf = (w.p / w.rho) * pow(10, ((rand()%21)*0.1 - 1));
            double alpha = (rand()%1001)*0.01 - 5;  //Really large alpha can cause cooling to stall away from T0

            auto s = Source::PowerCooling(lambda0, alpha, T0, Tf);
            assert(s.isStiff());
           
            if (w.p / w.rho <= Tf) {
                assert(s.integrate(1.0, w).E == 0);
            } else {
                assert(s.integrate(1.0, w).E < 0);
                
                //Calculate time needed to hit floor
                double dt = T0 / ((_gamma-1) * w.rho * lambda0);
                if (std::abs(alpha-1) < 1e-8) {
                    dt *= -log(Tf * w.rho / w.p);
                } else {
                    dt *= (std::pow(Tf / T0, 1-alpha) - std::pow(w.p/(w.rho*T0), 1-alpha))/(alpha-1);
                }
                
                auto wf = w;
                wf += s.integrate(1.2*dt, w); //Overshoot the floor
                assert(approx(wf.p/wf.rho, Tf, 1e-14)); //Clamp to floor
            }
        }
    }
}

void DRAGON_Test::verify_source_power_cool_analytic() {
    PrimitiveState w;
    for(int i=0; i<10; i++){
        w.rho = (rand()%1000001)*1e-3;
        w.v = {(rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3};
        w.p = (rand()%1000001)*1e-3;
        
        for(double alpha = -1; alpha <=2; alpha += 0.5){
            for(int j=0; j<100; j++){
                double lambda0 = (rand()%1000001)*1e-12, dt = (rand()%1000001)*1e-6;
                double T0 = (w.p / w.rho) * pow(10, ((rand()%21)*0.1 - 1));
                double Tf = (w.p / w.rho) * pow(10, ((rand()%100)*0.01 - 1));
                Source::PowerCooling s(lambda0, alpha, T0);
                Source::PowerCooling s2(lambda0, alpha, T0, Tf);

                
                double tau = T0 / ((_gamma-1) * w.rho * lambda0);
                double expected;
                if (alpha == 1) {
                    expected = (w.p/w.rho) * std::exp(-dt / tau);
                } else {
                    double _T = std::pow(w.p/(w.rho*T0), 1-alpha) + (alpha-1) * dt/tau;
                    expected = _T <= 0 ? 0.0 : T0 * std::pow(_T, 1/(1-alpha));
                }
                if (alpha >= 1) assert(expected > 0);
                
                PrimitiveState w2 = w;
                w2 += s.integrate(dt, w);
                assert(approx(w2.p/w2.rho, expected));
                assert(w2.rho == w.rho);
                assert(w2.v == w.v);
                assert(w2.B == w.B);
                
                //Floor Interaction
                PrimitiveState wf = w;
                wf += s2.integrate(dt, w);
                if(Tf < expected){ //If above floor, independent of floor
                    assert(wf.p/wf.rho == w2.p/w2.rho);
                } else { //If should be at/below floor, hits floor to within tolerance
                    assert(approx(wf.p/wf.rho, Tf));
                }
                assert(w2.rho == w.rho);
                assert(w2.v == w.v);
                assert(w2.B == w.B);
            }
        }
    }
}
