//
//
//  Config.h
//  DRAGON/Examples/Hydro/Hydrostatic-Equilibrium
//
//  Created by Bobbie Markwick on 7/07/2026.
//

#ifndef Config_h
#define Config_h

#include <string>

//MARK: How to use this file
//If something is indented once and sits above something else, it is one of the options for the something else
    //For example, RIEMANN default has several choices listed above it, such as RIEMANN_EXACT, RIEMANN_HLLC, RIEMANN_ROE, etc
    //For most of these choice items, you also have this option available, which allows you to choose the option at runtime (see the bottom of this header file)
        #define CHOOSE_RUNTIME -1 //Not available for choices in the File I/O section
//If something is indented and sits below something else, it is an option specific to that setting.
    //For example, RIEMANN_ROE has Harten_Hyman  below it.
        //If Harten_Hyman is enabled, the roe solver includes the entropy fix. If you turn it off, it skips that step
        //If you aren't using the Roe solver, Harten_Hyman doesn't do antying
    //As another example, RIEMANN_VERIFY_FALLBACK has the constant riemann_fallback_param
        //This constant is used only in the execution of the RIEMANN_VERIFY_FALLBACK procedure
    //Indented and below generally priority over Indented and above (e.g. exact_riemann_max_iters is a parameter for RIEMANN_EXACT, not one of the options for RIEMANN_HLL [which doesn't even have options])

namespace DRAGON::Config{
//MARK: Top level Options
//This is a hydro problem, so no MHD
//#define MHD //Determines whether the simulation is run using MHD or Pure Hydrodynamics
        #define CT_CONSV_TOTAL_E 0 //Enforces total energy conservation, but more prone to numerical issues
        #define CT_CONSV_THERMAL 1 //Keeps thermal pressure unchanged by CT update. Violates strict energy conservation in exchange for being less prone to numerical issues
        #define CT_CONSV_BETA_GATED 2 //CT_CONSV_THERMAL if beta<ct_energy_beta, otherwise CT_CONSV_TOTAL_E
            constexpr double ct_energy_beta = 0.1;
            constexpr int fallback_weight_ct_beta = 0;//The fallback reporting weight for cells with beta<ct_energy_beta.
                //More specifically, the  ratio fallback_limit/fallback_weight_ct_beta gives the maximum number of cells which can use CT_CONSV_THERMAL mode before a restart is triggered, assuming no other fallbacks.
    #define CT_ENERGY_CONSV CT_CONSV_BETA_GATED

#define DIMENSION_UNSPLIT //Use an Unsplit advancement scheme for multidimensional flows
    #define CTU //Corner Transport Upwind.  Colella (1990). https://doi.org/10.1016/0021-9991(90)90233-Q


//Setting fallback_limit will cause an exception to be thrown if too many fallbacks are reported in a given timestep
//When a fallback behaviour occurs, a counter will be increased by that failure mode's weight. If this brings the threshold to (or above) fallback_limit, the step will restart.
//If fallback_limit is negative, then all fallback behaviours will apply so long as they successfully salvage a physical end result.
constexpr int fallback_limit = 0;

//MARK: Riemann Solver
//DRAGON offers several different choices of Riemann Solver in Hydrodynamic mode, and choice of HLL/D/E in MHD
    #define RIEMANN_EXACT 0 //Produces an exact solution to the Hydrodynamic Euler Equations using an iterative procedure
        #define EXACT_RAREFACTIONS_CHECK //Checks for the 2-rarefaction case before attempting an iterative procedure
        constexpr double exact_riemann_tolerance = 1E-12; //Defines the convergence threshold for the iterative procedure
        constexpr int exact_riemann_max_iters = 6; //Use a nonpostiive value for unlimited iterations
    #define RIEMANN_HLL 1 // Harten, Lax, and van Leer (1983). https://doi.org/10.1137/1025002
    #define RIEMANN_HLLC 2 // Toro, Spruce, and Speares (1994). https://doi.org/10.1007/BF01414629
    #define RIEMANN_HLLD 3 // Miyoshi and Kusano (2005). https://doi.org/10.1016/j.jcp.2005.02.017
        #define HLLD_PHYSICAL_SAFETY //Falls back to HLLE if star state is nonphysical
    #define RIEMANN_HLLE 4 //Einfeldt (1988). https://doi.org/10.1137/0725021
    #define RIEMANN_HLLX 5 //HLLC for Pure Hydro, HLLD for MHD
    #define RIEMANN_ROE 6 // Roe (1981). https://doi.org/10.1016/0021-9991(81)90128-5
        #define Harten_Hyman //Entropy Fix: Harten and Hyman (1983). https://doi.org/10.1016/0021-9991(83)90066-9
#define RIEMANN_DEFAULT RIEMANN_HLLX

//When using an approximate solver, verify that L-F*dt/dx and R+F*dt/dx are physical
//Check if physical. If not, recalculate tries Exact (Hydro only). Failing that, forces a restart
#ifndef MHD //I found this option to be somewhat detrimental if HLLD_PHYSICAL_SAFETY is on
#define RIEMANN_VERIFY_FALLBACK
    constexpr double riemann_fallback_param = 1.0; //Scales F*dt/dx for the purpose of physicality verificaiton
//    #define RIEMANN_FALLBACK_TRY_HLLE //try HLLE before Exact (Hydro) or restart (MHD)
#endif
constexpr int fallback_weight_riemann = 0; //The fallback reporting weight for Riemann solver fallbacks.
    //More specifically, the  ratio fallback_limit/fallback_weight_riemann gives the maximum number of fluxes use a different Riemmann solver than RIEMANN_DEFAULT before a step restart is triggered, assuming no other fallbacks.
    //This weight applies to both RIEMANN_VERIFY_FALLBACK and to HLLD_PHYSICAL_SAFETY fallbacks


//MARK: Time Control

constexpr double final_time = 1.0;
constexpr double dt = 0.01;

constexpr double cfl_coeff = 0.3; //The coefficient used together with the above to determine the maximum timestep size
constexpr double timestep_tolerance = 1e-14; //Timesteps smaller than this are treated as zero

//Courant, Friedrichs, and Lewy (1928). https://doi.org/10.1007/BF01448839
//The following variants are available for computing the CFL heuristic for each cell in a multidimensional grid
    #define CFL_ADD 1 //Adds the speeds for each dimension together: (|v.x|+a)/dx + (|v.y|+a)/dy + ...
    #define CFL_MAX 0 //Uses max[ (|v.x|+a)/dx, (|v.y|+a)/dy, ...]
    //Can set to any p>0 to use [ ((|v.x|+a)/dx)^p + ((|v.y|+a)/dy)^p + ... ]^(1/p)
#define CFL_CALCULATION CFL_ADD


//MARK: MUSCL Reconstruction
//Comment the following line to only use a first order Godunov scheme
#define MUSCL_Hancock // van Leer (1979). https://doi.org/10.1016/0021-9991(79)90145-1
        #define LIMITER_MINMOD 0 //Most diffusive, prioritizes robustness
        #define LIMITER_MC 1 //Moderately compressive, sharper than minmod while still fairly well-behaved.
        #define LIMITER_VANLEER 2 //Smooth, less diffusive than minmod with gentle behavior across smooth gradients
        #define LIMITER_SUPERBEE 3 //Very compressive, sharply preserves discontinuities but can be aggressive
        #define LIMITER_VANALBADA 4 //Smooth, reduces clipping near smooth extrema while remaining shock-safe
    #define MUSCL_DEFAULT_LIMITER LIMITER_MINMOD
    constexpr int fallback_weight_MUSCL = 0;//The fallback reporting weight for MUSCL->constant fallbacks.
        //More specifically, the  ratio fallback_limit/fallback_weight_MUSCL gives the maximum number of cells which can fall back to constant reconstruction before a restart is triggered, assuming no other fallbacks.

//MARK: Source Terms
    #define RK2 0
    #define RK4 1
#define SRC_SPLIT_INTEGRATION RK2

#define SRC_INTEGRATION_PHYSICAL_SAFETY //Checks physicality of each source update. If unphysical, tries again with half timesteps


//MARK: Performance

//Helps the Root level grid decide how many children to split into.
//The actual number of threads may exceed this number in order to keep the domains closer to cubical.
//For systems with limited memory, you may want to make this even larger, see DRAGONWING's Config file for detials
constexpr int core_count = 16;


//******************************************************************//
//*DO NOT TOUCH anything below this line (but feel free to read it)*//
//******************************************************************//

//MARK: Choose at Runtime
#if RIEMANN_DEFAULT == CHOOSE_RUNTIME || defined(TESTMODE)
inline int riemann_choice = RIEMANN_EXACT;
#endif
#if MUSCL_DEFAULT_LIMITER == CHOOSE_RUNTIME || defined(TESTMODE)
inline int limiter_choice = LIMITER_MINMOD;
#endif
#if CFL_CALCULATION == CHOOSE_RUNTIME || defined(TESTMODE)
//If set to p>0,  CFL uses  speed = [ ((|v.x|+a)/dx)^p + ((|v.y|+a)/dy)^p +... ]^(1/p)
//If set to 0, CFL uses max[ (|v.x|+a)/dx, (|v.y|+a)/dy, ... ]
inline int cfl_choice = CFL_ADD;
#endif
#if CT_ENERGY_CONSV == CHOOSE_RUNTIME || defined(TESTMODE)
inline int CT_energy_choice = CT_CONSV_TOTAL_E;
#endif
#if SRC_SPLIT_INTEGRATION == CHOOSE_RUNTIME || defined(TESTMODE)
inline int src_integration_choice = RK2;
#endif
}

#endif
