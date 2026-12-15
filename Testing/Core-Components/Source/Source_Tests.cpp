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
    
    std::cout << "- RK2 Integration: ";
    verify_source_rk2_const();
    verify_source_rk2_zero();
    verify_source_rk2_gravity();
    verify_source_rk2_mass_inject();
    verify_source_rk2_drag();
    std::cout << "Passed\n";
    std::cout << "- RK4 Integration: ";
    verify_source_rk4_const();
    verify_source_rk4_zero();
    verify_source_rk4_gravity();
    verify_source_rk4_mass_inject();
    verify_source_rk4_drag();
    std::cout << "Passed\n";
    std::cout << "- Integration Dispatch: ";
    verify_source_rk_dispatch();
    std::cout << "Passed\n";
    std::cout << "- Timestep Halving Fallback: ";
    verify_source_timestep_halving_once();
    verify_source_timestep_halving_nested();
    std::cout << "Passed\n";
    
    
   
    
    std::cout << "- Axis Swaps: ";
    verify_source_swap_ID();
    verify_source_swap_XY();
    verify_source_swap_XZ();
    verify_source_swap_YZ();
    std::cout << "Passed\n";
    
    
    std::cout << "All Source Tests Passed.\n\n";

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

