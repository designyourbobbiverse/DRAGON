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

using namespace DRAGON_Test;
using namespace Config;

void DRAGON_Test::verify_source(bool output){
    std::cout << "Source Term Integration: \n";
    std::cout << "- RK2 Constant Source: ";
    verify_source_rk2_const();
    verify_source_rk2_zero();
    std::cout << "Passed\n";
    std::cout << "- RK4 Constant Source: ";
    verify_source_rk4_const();
    verify_source_rk4_zero();
    std::cout << "Passed\n";
    
    std::cout << "- Axis Swaps: ";
    verify_source_swap_ID();
    verify_source_swap_XY();
    verify_source_swap_XZ();
    verify_source_swap_YZ();
    std::cout << "Passed\n";
    
    
    std::cout << "All Source Tests Passed.\n\n";

}

//MARK: Helper class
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

//MARK: RK2

void DRAGON_Test::verify_source_rk2_const(){
    for(int i=0; i<10; i++){
        ConstSource S((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        double dt = (rand()%2000001)*1e-3;
        
        PrimitiveState w = make_state((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        
        expect_close(S.rk2(dt, w), S.S*dt);
    }
}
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
//MARK: RK4
void DRAGON_Test::verify_source_rk4_const(){
    for(int i=0; i<10; i++){
        ConstSource S((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        double dt = (rand()%2000001)*1e-3;
        
        PrimitiveState w = make_state((rand()%2000001)*1e-3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3-1e3, (rand()%2000001)*1e-3);
        
        expect_close(S.rk4(dt, w), S.S*dt);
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





//MARK: Source Swap
class vmap: public Source::EnergySource {
    double energy(const PrimitiveState &w) const override { return w.v.x*100 + w.v.y*10 + w.v.z; }
};
void DRAGON_Test::verify_source_swap_ID(){
    PrimitiveState w;
    for(int i=0; i<10; i++){
        w.rho = (rand()%2000001)*1e-3;
        w.v = {(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3};
        
        Source::UniformGravity g((rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3,(rand()%2000001)*1e-3 - 1e3);
        Source::SourceSwap sg(&g, Source::SourceSwap::ID);
        expect_close(g.source_density(w), sg.source_density(w));
        
        vmap v;
        Source::SourceSwap sv(&v, Source::SourceSwap::ID);
        expect_close(sv.source_density(w), v.source_density(w));
    }
}
void DRAGON_Test::verify_source_swap_XY(){
    PrimitiveState w = make_state(1, 20, 30, 40, 5);
    //Input Swap
    vmap v;
    Source::SourceSwap sv(&v, Source::SourceSwap::XY);
    assert(sv.source_density(w).E == 3240);
    //Output Swap
    Source::UniformGravity g(1,2,3);
    Source::SourceSwap sg(&g, Source::SourceSwap::XY);
    expect_close(sg.source_density(w).mom, g.source_density(w).mom.swappedXY());
}
void DRAGON_Test::verify_source_swap_XZ(){
    PrimitiveState w = make_state(1, 20, 30, 40, 5);
    //Input Swap
    vmap v;
    Source::SourceSwap sv(&v, Source::SourceSwap::XZ);
    assert(sv.source_density(w).E == 4320);
    //Output Swap
    Source::UniformGravity g(1,2,3);
    Source::SourceSwap sg(&g, Source::SourceSwap::XZ);
    expect_close(sg.source_density(w).mom, g.source_density(w).mom.swappedXZ());
}
void DRAGON_Test::verify_source_swap_YZ(){
    PrimitiveState w = make_state(1, 20, 30, 40, 5);
    //Input Swap
    vmap v;
    Source::SourceSwap sv(&v, Source::SourceSwap::YZ);
    assert(sv.source_density(w).E == 2430);
    //Output Swap
    Source::UniformGravity g(1,2,3);
    Source::SourceSwap sg(&g, Source::SourceSwap::YZ);
    expect_close(sg.source_density(w).mom, g.source_density(w).mom.swappedYZ());
}
