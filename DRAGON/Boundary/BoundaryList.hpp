//
//  BoundaryList.hpp
//  DRAGON/Boundary
//
//  Created by Bobbie Markwick on 29/05/2026.
//

#ifdef BOUNDARY_LIST_HPP //Guard against accidental include

#include <vector>

#include <memory> //std::unique_ptr
#include <utility> //std::forward
#include <concepts> //std::derived_from
#include <type_traits> //std::decay_t

#include <stdexcept> //For error handling (if user tries to append a list to itself)

namespace DRAGON::Boundary {
template<class T> concept BoundaryElement = //Can't put lists inside of lists (this keeps everything well-defined)
    !std::derived_from<std::decay_t<T>, BoundaryList> && std::derived_from<std::decay_t<T>, GhostFill>;


class BoundaryList : public GhostFill {
private:
    std::vector<std::unique_ptr<GhostFill>>  boundaries;
public:
    using GhostFill::apply;
    
    //Can construct something like BoundaryList(Reflective(X), Periodic(Y))
    template<BoundaryElement... Bs> BoundaryList(Bs&&... bs) : GhostFill(X | Y | Z, true){
        (append(std::forward<Bs>(bs)), ...);
    }
    
    BoundaryList(const BoundaryList&) = delete; //No copying
    BoundaryList(BoundaryList&&) noexcept = default;
    BoundaryList& operator=(BoundaryList&& b) noexcept {
        if (this != &b) boundaries = std::move(b.boundaries);
        return *this;
    }
    template<BoundaryElement B> BoundaryList& operator=(B&& b){
        clear();
        append(std::forward<B>(b));
        return *this;
    }
    
    
    //MARK: Append
    //Add an element to the end of the list
    template<BoundaryElement B> void append(B&& b){
        static_assert(std::derived_from<std::decay_t<B>, GhostFill>);
        boundaries.push_back(std::make_unique<std::decay_t<B>>(std::forward<B>(b)));
        stale = true;//Require recalculation of implied outflow
    }
    //Add (explicit) elements from another list to the end of the list
    inline void append(BoundaryList&& bs){
        if(this == &bs) throw std::logic_error("Cannot add a list to itself");
        for (auto& b : bs.boundaries)  boundaries.push_back(std::move(b));
        bs.boundaries.clear();
        stale = true;//Require recalculation of implied outflow
    }
    
    //MARK: Prepend
    //Add an element to the beginning of the list (but after any implicit outflow)
    template<BoundaryElement B> void prepend(B&& b){
        static_assert(std::derived_from<std::decay_t<B>, GhostFill>);
        boundaries.insert(boundaries.begin(), std::make_unique<std::decay_t<B>>(std::forward<B>(b)));
        stale = true;//Require recalculation of implied outflow
    }
    //Add (explicit) elements from another list to the beginning of this list (but after any implicit outflow)
    inline void prepend(BoundaryList&& bs){
        if(this == &bs) throw std::logic_error("Cannot add a list to itself");
        bs.append(std::move(*this));
        boundaries = std::move(bs.boundaries);
        stale = true;//Require recalculation of implied outflow
    }
    //MARK: Clear
    //Remove all elements from the list
    void clear(){
        boundaries.clear();
        stale = true;//Require recalculation of implied outflow
    }
    
    //MARK: Apply
    
    void apply(Grid1D &grid) override{
        if (stale) resetImplicit();//Recalculate implicit outflow faces
        implicits.apply(grid);//Apply implicit outflow
        for (auto& b : boundaries)  b->apply(grid);//Apply the explicit boundaries in order
    }
    void apply(Grid2D &grid) override{
        if (stale) resetImplicit();//Recalculate implicit outflow faces
        implicits.apply(grid);//Apply implicit outflow
        for (auto& b : boundaries)  b->apply(grid);//Apply the explicit boundaries in order
    }
    inline void apply(Grid3D &grid) override{
        if (stale) resetImplicit();//Recalculate implicit outflow faces
        implicits.apply(grid);//Apply implicit outflow
        for (auto& b : boundaries)  b->apply(grid);//Apply the explicit boundaries in order
    }
    
private:
    //MARK: Implied Outflow
    Outflow implicits;
    bool stale = true;//If true, needs to recalculate implicit outflow before applying boundary
    void resetImplicit(){
        int uncoveredFaces = X | Y | Z; //Determine which faces are not handled by any elements in the list
        for (auto& b : boundaries)  uncoveredFaces &= ~b->get_faces();
        implicits = Outflow(uncoveredFaces);
        stale = false;//Reset complete
    }
};
}

//MARK: + Operators
template<DRAGON::Boundary::BoundaryElement A, DRAGON::Boundary::BoundaryElement B> DRAGON::Boundary::BoundaryList operator+(A&& a, B&& b){
    DRAGON::Boundary::BoundaryList result;
    result.append(std::forward<A>(a));
    result.append(std::forward<B>(b));
    return result;
}
template<DRAGON::Boundary::BoundaryElement B> DRAGON::Boundary::BoundaryList& operator+=(DRAGON::Boundary::BoundaryList& lhs, B&& rhs){
    lhs.append(std::forward<B>(rhs));
    return lhs;
}
template<DRAGON::Boundary::BoundaryElement A> DRAGON::Boundary::BoundaryList operator+(A&& lhs, DRAGON::Boundary::BoundaryList rhs){
    rhs.prepend(std::forward<A>(lhs));
    return rhs;
}
template<DRAGON::Boundary::BoundaryElement B> DRAGON::Boundary::BoundaryList operator+(DRAGON::Boundary::BoundaryList lhs, B&& rhs){
    lhs += std::forward<B>(rhs);
    return lhs;
}

inline DRAGON::Boundary::BoundaryList& operator+=(DRAGON::Boundary::BoundaryList& lhs, DRAGON::Boundary::BoundaryList rhs){
    lhs.append(std::move(rhs));
    return lhs;
}
inline DRAGON::Boundary::BoundaryList operator+(DRAGON::Boundary::BoundaryList lhs, DRAGON::Boundary::BoundaryList rhs) {
    lhs += std::move(rhs);
    return lhs;
}




#else
#warning BoundaryList.hpp appears to have been included accidentally. Typically, you want to include Boundary.h instead.
#endif
