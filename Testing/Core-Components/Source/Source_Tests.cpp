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
#include "src_helpers.hpp"
#include <cstdlib>  //For rand()
#include <iostream> //For std::cout

#include <utility>  //std::move

using namespace DRAGON_Test;
using namespace Source;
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
   
    
    std::cout << "- Source Lists:\n ";
    std::cout << "\t- Constructor: ";
    verify_source_list_constructor();
    std::cout << "Passed\n";
    std::cout << "\t- Operators: ";
    verify_source_list_operators();
    std::cout << "Passed\n";
    std::cout << "\t- Phase Separation: ";
    verify_source_sublist_split();
    std::cout << "Passed\n";
    std::cout << "\t- Sublist Integration: ";
    verify_source_sublist_order();
    verify_source_sublist_constsrc();
    verify_source_sublist_sequential();
    std::cout << "Passed\n";
    std::cout << "\t- Sublist is a live view: ";
    verify_source_sublist_live();
    std::cout << "Passed\n";
    
    std::cout << "- Axis Swaps: ";
    verify_source_swap_ID();
    verify_source_swap_XY();
    verify_source_swap_XZ();
    verify_source_swap_YZ();
    std::cout << "Passed\n";
    
    
    std::cout << "All Source Tests Passed.\n\n";

}



//MARK: Axis Swap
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



//MARK: List Helper class
//Appends its id to a shared log on every call. Its density is E = 2^id.
class RecorderSrc : public Source::SourceTerm {
public:
    int id;
    std::vector<int>* log;
    bool stiff;
    RecorderSrc(int id_, std::vector<int>& log_, bool stiff_ = true): id(id_), log(&log_), stiff(stiff_) {}
    
    ConservativeState source_density(const PrimitiveState&) const override {
        log->push_back(id);
        ConservativeState S{};
        S.E = std::ldexp(1.0, id);
        return S;
    }
    //Override: stiff phase logs each element exactly once, in visit order.
    ConservativeState integrate(double dt, const PrimitiveState&w) const override {
        return source_density(w)* dt;
    }
    bool isStiff() const override { return stiff; }
};
std::vector<int> order(const Source::SourceList& L, std::vector<int>& log){
    log.clear();
    L.sublist(Source::stiff_forward).integrate(1.0, DRAGON_Test::make_state(1,0,0,0,1));
    return log;
}


//MARK: List Tests
void DRAGON_Test::verify_source_list_constructor(){
    PrimitiveState w = make_state(1,0,0,0,1);
    //Empty List
    const SourceList L;
    assert(L.count() == 0);
    assert(identical(L.source_density(w), ConservativeState{}));
    
    //Variadic Constructor
    std::vector<int> log;
    const SourceList L2(RecorderSrc(1, log), RecorderSrc(2, log), RecorderSrc(3, log));
    assert(L2.count() == 3);
    assert(L2.source_density(w).E == 2.0 + 4.0 + 8.0);
}


void DRAGON_Test::verify_source_list_operators(){
    std::vector<int> log;
    const RecorderSrc r0(0, log), r1(1, log), r2(2, log), r3(3, log), r4(4, log), r5(5, log);
    //E + E
    SourceList A = r1 + r2;
    assert((order(A, log) == std::vector<int>{1, 2}));
    //L + E
    SourceList B = std::move(A) + r3;
    assert((order(B, log) == std::vector<int>{1, 2, 3}));
    //L += E
    B += r4;
    assert((order(B, log) == std::vector<int>{1, 2, 3, 4}));
    //E + L
    SourceList C = r0 + std::move(B);
    assert((order(C, log) == std::vector<int>{0, 1, 2, 3, 4}));
    //L + L
    SourceList D = SourceList(r1) + SourceList(r2, r3);
    assert((order(D, log) == std::vector<int>{1, 2, 3}));
    //L += L
    D += SourceList(r4);
    assert((order(D, log) == std::vector<int>{1, 2, 3, 4}));
    //L = L (move)
    SourceList E;
    E = std::move(D);
    assert((order(E, log) == std::vector<int>{1, 2, 3, 4}));
    assert(D.count() == 0);
    //L = E
    E = r5;
    assert((order(E, log) == std::vector<int>{5}));
    SourceList F(r1, r2, r3);
    F = RecorderSrc(r4);
    assert(F.count() == 1);
    assert((order(F, log) == std::vector<int>{4}));
    
    //L.prepend(E)
    SourceList X(r1), Y(r3, r4), Z(r5);
    //L.append(E)
    X.append(r2);
    assert((order(X, log) == std::vector<int>{1, 2}));
    //L.prepend(E)
    X.prepend(r0);
    assert((order(X, log) == std::vector<int>{0, 1, 2}));
    //L.append(L)
    X.append(std::move(Y));
    assert((order(X, log) == std::vector<int>{0, 1, 2, 3, 4}));
    assert(Y.count() == 0);
    //L.prepend(L)
    X.prepend(std::move(Z));
    assert((order(X, log) == std::vector<int>{5, 0, 1, 2, 3, 4}));
    assert(Z.count() == 0);
    
    //value copy checks
    Source::UniformGravity g0(0, -1, 0);
    Source::SourceList G;
    G.append(g0);
    g0.g.y = -5;    //Must not reach the list's copy
    assert(G.source_density(make_state(1,0,0,0,1)).mom.y == -1.0);
    
    //Self aliasing checks
    SourceList L(r1, r2);
    try {
        L.append(std::move(L));
        assert(false); // Was supposed to throw
    } catch (const std::logic_error&) { }
    assert((order(L, log) == std::vector<int>{1, 2}));
    try {
        L.prepend(std::move(L));
        assert(false); // Was supposed to throw
    } catch (const std::logic_error&) { }
    assert((order(L, log) == std::vector<int>{1, 2}));

    L += std::move(L);  //By-value parameter: moves out, then back in
    assert((order(L, log) == std::vector<int>{1, 2}));
}


//MARK: Sublists
void DRAGON_Test::verify_source_sublist_split(){
    std::vector<int> log;
    const PrimitiveState w = make_state(1, 0, 0, 0, 1);
    const SourceList L(RecorderSrc(1, log, false), RecorderSrc(2, log, true), RecorderSrc(3, log, false), RecorderSrc(4, log, true));

    const auto N = L.sublist(Source::nonstiff);
    assert(N.source_density(w).E == 2.0 + 8.0);
    assert (!N.isStiff());
    
    const auto F = L.sublist(Source::stiff_forward);
    assert(F.source_density(w).E == 4.0 + 16.0);
    assert(F.isStiff());
    assert(identical(N.source_density(w) + F.source_density(w), L.source_density(w)));

    const auto R = L.sublist(Source::stiff_reverse);
    assert(R.source_density(w).E == 16.0 + 4.0);
    assert(R.isStiff());
    assert(identical(F.source_density(w), R.source_density(w))); //For RecorderSrc it should be identical. Not true in general
    
    

    //A phase with no matching sources returns zero
    const SourceList onlyN(RecorderSrc(1, log, false), RecorderSrc(3, log, false));
    const SourceList onlyR(RecorderSrc(2, log, true), RecorderSrc(4, log, true));
    log.clear();
    assert(identical(onlyN.sublist(Source::stiff_forward).integrate(0.1, w), ConservativeState{}));
    assert(identical(onlyN.sublist(Source::stiff_reverse).integrate(0.1, w), ConservativeState{}));
    assert(identical(onlyR.sublist(Source::nonstiff).integrate(0.1, w), ConservativeState{}));
    assert(log.empty());
}

void DRAGON_Test::verify_source_sublist_order(){
    std::vector<int> log;
    const PrimitiveState w = make_state(1, 0, 0, 0, 1);
    const SourceList L(RecorderSrc(1, log, false), RecorderSrc(2, log, true), RecorderSrc(3, log, false), RecorderSrc(4, log, true));

        const int prev = Config::src_integration_choice;
        Config::src_integration_choice = RK2;
    
        log.clear();
    L.sublist(Source::stiff_forward).integrate(0.1, w);
    assert((log == std::vector<int>{2, 4}));
    
        log.clear();
    L.sublist(Source::stiff_reverse).integrate(0.1, w);
    assert((log == std::vector<int>{4, 2}));

        log.clear();
    L.sublist(Source::stiff_forward).source_density(w);
    assert((log == std::vector<int>{2, 4}));
        log.clear();
    L.sublist(Source::stiff_reverse).source_density(w);
    assert((log == std::vector<int>{4, 2}));

    //Non-stiff integrates the summed density with RK2: two stages, non-stiff elements only
        log.clear();
    L.sublist(Source::nonstiff).integrate(0.1, w);
    assert((log == std::vector<int>{1, 3, 1, 3}));
    
        Config::src_integration_choice = prev;
}

void DRAGON_Test::verify_source_sublist_constsrc(){
        const int prev = Config::src_integration_choice;
        Config::src_integration_choice = RK2;
    
    std::vector<int> log;
    const PrimitiveState w = make_state(1, 0, 0, 0, 1);
    ConservativeState S{}, zero{}; S.E = -0.1;
    const double dt = 0.25;
    
    const SourceList N(ConstSource(0,0,0,0,S.E, false)), Nz(ConstSource(0,0,0,0,0, false));
    assert(identical(N.sublist(Source::nonstiff).integrate(dt, w), S * dt));
    assert(identical(Nz.sublist(Source::nonstiff).integrate(dt, w), zero));

    const SourceList R(ConstSource(0,0,0,0,S.E, true)), Rz(ConstSource(0,0,0,0,0, true));
    assert(identical(R.sublist(Source::stiff_forward).integrate(dt, w), S * dt));
    assert(identical(Rz.sublist(Source::stiff_forward).integrate(dt, w), zero));

    assert(identical(R.sublist(Source::stiff_reverse).integrate(dt, w), S * dt));
    assert(identical(Rz.sublist(Source::stiff_reverse).integrate(dt, w), zero));
    
        Config::src_integration_choice = prev;
}



void DRAGON_Test::verify_source_sublist_sequential(){
        const int prev = Config::src_integration_choice;
        Config::src_integration_choice = RK2;
    const PrimitiveState w0 = make_state(1, 0, 0, 0, 1);
    
    class StiffDecay : public Source::EnergySource {
    public:
        double k;
        explicit StiffDecay(double k_): k(k_) {}
        double energy(const PrimitiveState& w) const override { return -k * w.p / (_gamma - 1); }
        bool isStiff() const override { return true; }
    };
    const StiffDecay decay(1.0);
    const ConstSource heat(0,0,0,0,0.5, true);
    const SourceList L(decay, heat);
    const double dt = 0.3;
    
    ConservativeState fwd{};
    fwd += decay.integrate(dt, w0);
    fwd += heat.integrate(dt, w0 + fwd);
    assert(identical(L.sublist(Source::stiff_forward).integrate(dt, w0), fwd));

    ConservativeState rev{};
    rev += heat.integrate(dt, w0);
    rev += decay.integrate(dt, w0 + rev);
    assert(identical(L.sublist(Source::stiff_reverse).integrate(dt, w0), rev));

        Config::src_integration_choice = prev;
}

//A sublist is a live view of its parent's vector (DistGrid relies on this)
void DRAGON_Test::verify_source_sublist_live(){
    std::vector<int> log;
    const PrimitiveState w = make_state(1, 0, 0, 0, 1);

    SourceList L(RecorderSrc(1, log, false));
    const auto sub = L.sublist(Source::nonstiff);
    L.append(RecorderSrc(3, log, false));
    assert(sub.source_density(w).E == 2.0 + 8.0);
    
    
    //Nested Behaviours
    const SourceList parent(RecorderSrc(1, log, false), RecorderSrc(2, log, true), RecorderSrc(3, log, false));
    SourceList child;
    child = parent.sublist(Source::nonstiff);

    assert(child.count() == 1);
    assert(identical(child.sublist(Source::nonstiff).source_density(w), parent.sublist(Source::nonstiff).source_density(w)));

    log.clear();
    child.sublist(Source::stiff_forward).integrate(0.1, w);
    child.sublist(Source::stiff_reverse).integrate(0.1, w);
    assert(log.empty());
}


