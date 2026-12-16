#include "fewbody/helium.hpp"
#include <iomanip>
#include <iostream>
#include <chrono>
int main(int argc,char** argv) {
    double alpha=argc>1 ? std::stod(argv[1]) : 2;
    for(int i=2;i<argc;++i) {
        auto start=std::chrono::steady_clock::now();
        auto s=fewbody::helium(std::stoi(argv[i]),alpha);
        std::cout << s.basis.size() << " terms: " << std::setprecision(16) << s.energy << " Ha in "
                  << std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count() << " s" << std::endl;
    }
}
