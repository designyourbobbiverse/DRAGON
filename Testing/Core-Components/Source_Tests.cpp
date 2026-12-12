//
//  Source_Tests.cpp
//  DRAGON/Testing/Core-Components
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

void DRAGON_Test::verify_source(bool output){
    std::cout << "Source Terms: \n";
    std::cout << "- Energy Source: ";
    verify_source_energy();
    std::cout << "Passed\n";
    std::cout << "- Momentum Source: ";
    verify_source_force();
    verify_source_force_rest();
    std::cout << "Passed\n";
    std::cout << "- Mass Source: ";
    verify_source_mass();
    verify_source_mass_sink();
    verify_source_mass_overrides();
    std::cout << "Passed\n";
    std::cout << "All Source Tests Passed.\n\n";

}
void DRAGON_Test::verify_sources(bool output){
    std::cout << "Built In Source Terms: \n";
    std::cout << "- Uniform Gravity: ";
    verify_source_uniform_gravity();
    std::cout << "Passed\n";
    std::cout << "All Built in Sources Passed.\n\n";

}


//MARK: Source Swap

void DRAGON_Test::verify_source_swap(){
    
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
void DRAGON_Test::verify_source_mass(){
    
}
void DRAGON_Test::verify_source_mass_overrides(){
    
}
void DRAGON_Test::verify_source_mass_sink(){
    
}





//MARK: Built in Source Types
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
