//
//  Source.hpp
//  DRAGON/Source
//  User-Facing Header file
//
//  Created by Bobbie Markwick on 04/09/2026.
//

#ifndef Source_hpp
#define Source_hpp


#include "FluidElement/FluidElement.hpp"
namespace DRAGON{
class Grid;
class Grid1D;
class Grid2D;
class Grid3D;
}


namespace DRAGON::Source{

//To define a source term, subclass Source.
class SourceTerm{
public:
    //This function should return the source terms (in conservative form)
    virtual ConservativeState source_density(const PrimitiveState& w, double t=0) const = 0;
    
    //Integrate the source term ODE over dt, starting from initial (w0, t0)
    //Default implementation chooses RK2 vs RK4 based on Config.h
    //Override to provide manual implicit integration stiff sources
    virtual ConservativeState integrate(double dt, const PrimitiveState& w0, double t0=0) const ;
    ConservativeState rk2(double dt, const PrimitiveState& w0, double t0=0) const ;
    ConservativeState rk4(double dt, const PrimitiveState& w0, double t0=0) const ;
    
    //Sweep integration over grid
    void advance(Grid& grid, double dt) const ;
    void advance(Grid1D& grid, double dt) const ;
    void advance(Grid2D& grid, double dt) const ;
    void advance(Grid3D& grid, double dt) const ;
    
    
    //Tells DRAGON whether this source term is stiff
    //Stiff term integration is always split to the advection step
    //Non-stiff terms are integrated as part of unsplit advection, or split in advection
    virtual bool isStiff() const { return false; }
    
    
    virtual ~SourceTerm() = default;
};

//MARK: Source Aggregation
//Contains a list of sources, computes source_density by adding all of the different sources together
class SourceList; //See SourceList.hpp
//Supported Addition and Assignment operators
//List = Element + Element (Element is any SourceTerm that isn't also another SourceList)
//List = List + Element
//List += Element
//List = Element + List
//List = List + List
//List += List
//List = List
//List = Element


//MARK: SourceSwap
//Used when passing a SourceTerm to an API which is blindly working in swapped coordinates (eg MUSCL for Y/Z interface states)
//Instead of giving the API your raw source object, you wrap it in a SourceSwap
//source_density will handle swapping to the global coordinate system, and then back to the caller's swapped system
class SourceSwap: public SourceTerm {
public:
    typedef enum { ID, XY, XZ, YZ } AxisPair;
private:
    const SourceTerm*  src;
    AxisPair axs = ID;
public:
    SourceSwap(const SourceTerm* s, const AxisPair a): src(s), axs(a) {}
    ConservativeState source_density(const PrimitiveState &w, double t=0) const override;
};







//MARK: Source Types
//These are intermediate-parent classes.
//Subclass these to add a source term to one conservative component without needing to manually compute the derived components (e.g. provide force f and the work f*v will be computed for you).

//Mass Sources
//Provide the density source term, and the other components will be computed for you
//Assumes the injected mass is comoving and in thermal equilibrium with the fluid
class MassSource: public SourceTerm{
public:
    virtual double density(const PrimitiveState& w, double t)  const = 0; //Provide the source term for the rho component
    virtual vec3 velocity(const PrimitiveState& w, double t) const ; //Override this if the source isn't comoving with the fluid
    virtual double thermal_energy(const PrimitiveState& w, double t) const ; //Override this if the source isn't in thermal equilibrium with the fluid
    virtual ConservativeState source_density(const PrimitiveState& w, double t=0) const override;
};

//Momentum Sources for net forces
//Provide the force vector, energy term f*v will be added automatically
class MomentumSource: public SourceTerm{
public:
    virtual vec3 force(const PrimitiveState& w, double t) const  = 0; //Provide the source term for the rho*v component
    virtual ConservativeState source_density(const PrimitiveState& w, double t=0) const override;
};
//Energy Sources for adding (or removing) energy via isotropic transfer
class EnergySource: public SourceTerm{
public:
    virtual double energy(const PrimitiveState& w, double t) const = 0; //Provide the source term fro the E component
    ConservativeState source_density(const PrimitiveState& w, double t=0) const override;
};


}



//Keep the implmentation of SourceList in a separate file
#define SOURCE_LIST_HPP
#include "Source/Infrastructure/SourceList.hpp"

#endif
