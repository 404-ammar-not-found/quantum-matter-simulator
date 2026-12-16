#include "data/reference.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace reference;
void check(bool ok,const char* message) {
    if(!ok) throw std::runtime_error(message);
}
int main(int argc,char** argv) try {
    Path dir=argc==2 ? argv[1] : "datasets/raw";
    auto db=nuclear(dir);
    check(db.masses.size()==3723 && db.levels.size()==6151,"Incomplete nuclear tables");
    auto top=db.mostBoundMeasured();
    check(top==Isotope{62,28},"Binding energy ranking");
    auto& t=db.levels.at({3,1});
    check(t.halfLife=="12.32" && t.unit=="y" && t.branches=="B-=100" &&
          std::abs(db.masses.at({3,1}).atomicU-3.01604928140)<1e-11,"Tritium data");
    check(db.masses.at({3,3}).massEstimated && !db.masses.at(top).bindingEstimated,"AME qualifiers");
    std::cout<<db.masses.size()<<" masses, "<<db.levels.size()<<" levels; maximum measured binding/A: Z="
             <<top.z<<" A="<<top.a<<" ("<<db.masses.at(top).bindingKeVPerNucleon<<" keV)\n";
    auto path=db.dominantAlphaBetaPath({238,92});
    int alphas=0,betas=0;
    for(size_t i=1;i<path.size();++i) {
        if(path[i].a==path[i-1].a) ++betas; else ++alphas;
    }
    check(path.back()==Isotope{206,82} && alphas==8 && betas==6,"Uranium isotope path");
    check(db.dominantAlphaBetaPath({3,1}).back()==Isotope{3,2},"Tritium daughter");
    std::cout<<"U-238 majority isotope path: "<<alphas<<" alpha, "<<betas<<" beta-minus to Pb-206\n";
    constexpr double year=31557600.;
    auto half=db.majorityPopulations({3,1},12.32*year);
    check(std::abs(half[0]-0.5)<1e-15 && std::abs(half[1]-0.5)<1e-15,"Tritium half-life");
    for(double years:{0.,1.,1e6,4.469e9,1e12}) {
        auto a=db.majorityPopulations({238,92},years*year,256);
        auto b=db.majorityPopulations({238,92},years*year,512);
        for(size_t i=0;i<a.size();++i) check(std::abs(a[i]-b[i])<1e-15,"Bateman precision");
        check(std::abs(a.front()-std::exp2(-years/4.469e9))<1e-15,"Uranium survival");
        if(years==1e12) check(a.back()>0.999999,"Stable lead limit");
        std::cout<<years<<" years: U-238 "<<a.front()<<", Pb-206 "<<a.back()<<" (majority only)\n";
    }
    auto fit=argon(dir/"E3.dat");
    check(std::abs(fit.beta.front()-0.868208427187409)<1e-14 &&
          std::abs(fit.linear.back()+5866.85814452221)<1e-10,"Argon parameter order");
    std::cout<<"Ar3: "<<fit.beta.size()<<" nonlinear, "<<fit.linear.size()<<" linear coefficients\n";
    // SI Ar3.f, only output format changed from g14.6 to es26.17.
    struct Case {std::array<double,3> r; double ha;};
    for(auto [r,expected]:{
        Case{{7,7,7},1.68994378082525745e-5},Case{{6,7,8},1.90871664351685802e-5},
        Case{{7,7,14},-3.12764040697102561e-6},Case{{5,5,5},-1.86117613886624010e-3},
        Case{{10,11,12},3.22989280513847552e-7},Case{{5.25,8.1,11.9},-4.61893720320022451e-7}}) {
        double error=std::abs(fit.energy(r)-expected);
        std::cout<<"Ar3 error: "<<error<<" Ha\n";
        check(error<1e-15,"Ar3 reference energy");
        check(fit.energy({r[2],r[0],r[1]})==fit.energy(r),"Ar3 permutation");
    }
    for(int n:{2,3}) {
        auto samples=water(dir/(std::to_string(n)+"b_data.xyz"),n);
        check(samples.size()==(n==2 ? 70997 : 45332),"Water dataset size");
        const auto& first=samples.front();
        check(std::abs(first.manyBody*627.509474-(n==2 ? -0.039282063 : -1.9680502))<1e-8,
              "Many-body energy conversion");
        check(std::abs(first.positions[0][0]*0.529177210544-(n==2 ? 0 : -4.65604170))<1e-10,
              "Coordinate conversion");
        std::cout<<samples.size()<<" water "<<n<<"-mers\n";
    }
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
