#include "fewbody/h2.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
int main() {
    constexpr double r=1.4011;
    try {
        for(int n : {128,256,512,1024,1536,2048,3072}) {
            auto basis=fewbody::trialBasis(n,r);
            double e=fewbody::molecule(basis,r);
            std::cout<<n<<" terms: "<<std::setprecision(14)<<e<<" Ha, reference difference "<<e+1.174475931<<std::endl;
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
