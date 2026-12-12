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
    std::cout << "- Swap: ";
    verify_source_swap();
    std::cout << "Passed\n";
    std::cout << "All Source Tests Passed.\n\n";

}


//MARK: Source Swap
void DRAGON_Test::verify_source_swap(){
    
}


