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
#include <cmath>        //For pow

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
    for(int i=0; i<100; i++){
        double lambda0 = (rand()%1000001)*1e-3;
        double T0 = (rand()%1000001)*1e-3;
        double alpha = (rand()%2001)*0.01 - 10;

        auto s = Source::PowerCooling(lambda0, alpha, T0);
        assert(s.isStiff());
        
        for(int j=0; j<10; j++){
            w.rho = (rand()%1000001)*1e-3;
            w.v = {(rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3};
            w.p = (rand()%1000001)*1e-3;
            #ifdef MHD
            w.B = {(rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3, (rand()%2000001)*1e-3 - 1e3};
            #endif
            double expected = - w.rho*w.rho * lambda0 * std::pow((w.p / w.rho)/T0, alpha);

            auto S = s.source_density(w);
            assert(approx(S.E,expected));
            
            //Energy Only
            assert(S.rho == 0);
            assert(S.mom.x == 0 && S.mom.y == 0 && S.mom.z == 0);
            //MHD Independence
            #ifdef MHD
            assert(S.B.x == 0 && S.B.y == 0 && S.B.z == 0);
            w.B = {0,0,0};
            auto S2 = s.source_density(w);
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
            auto s1 = Source::PowerCooling(lambda0, alpha, T0);
            auto s2 = Source::PowerCooling(lambda0, alpha, T0, Tf);

            assert(lambda0 >= 0 && T0 > 0 && Tf >= 0); //If any of those are false, the constructor must throw
        } catch(...){
            assert(lambda0 < 0 || T0 <= 0 || Tf < 0);
        }
    }
}
