//
//  src_helpers.hpp
//  DRAGON/Testing/Core-Components/Source
//
//  Created by Bobbie Markwick on 15/12/2026.
//

#include "Testing.hpp"
#include "Source/Source.hpp"

#include <vector>       //For Logging
#include <cmath>        //For exp
#include "Constants.h"  //For _gamma

using namespace Config;

static bool identical(const ConservativeState& a, const ConservativeState& b){
    bool same = a.rho == b.rho && a.E == b.E
             && a.mom.x == b.mom.x && a.mom.y == b.mom.y && a.mom.z == b.mom.z;
    #ifdef MHD
    same = same && a.B.x == b.B.x && a.B.y == b.B.y && a.B.z == b.B.z;
    #endif
    return same;
}


class ConstSource: public Source::SourceTerm{
public:
    ConservativeState S;
    bool stiff;
    ConservativeState source_density(const PrimitiveState &w) const override { return S; }
    ConstSource(double rho, double vx, double vy, double vz, double E, bool stiff_ = false){
        S.rho = rho;
        S.mom = {rho*vx, rho*vy, rho*vz};
        S.E = E;
        stiff = stiff_;
    }
    bool isStiff() const override { return stiff; }
};
