#include <catch2/catch_test_macros.hpp>
#include "md/ring.hpp"
#include <cmath>

TEST_CASE("Free ring modes reconstruct bead spring energy and forces") {
    std::vector<double> x{0.3,-0.1,0.2,0.7,-0.4,0.65,0.1,-0.05};
    auto [energy,forces]=md::springs(x,3,2);
    double derivative=0;
    for (unsigned i=0;i<x.size();++i) derivative-=forces[i]*x[i];
    CHECK(std::abs(derivative-2*energy)<1e-12);
    auto initial=x;
    std::vector<double> p(x.size());
    md::freeStep(x,p,3,2,0.37);
    double final=md::springs(x,3,2).first;
    for(double v:p) final+=v*v/6;
    CHECK(std::abs(final-energy)<1e-11);
    md::freeStep(x,p,3,2,-0.37);
    for(unsigned i=0;i<x.size();++i) CHECK(std::abs(initial[i]-x[i])<1e-12);
}

TEST_CASE("Ring polymer oscillator converges to the quantum thermal variance") {
    double expected=0.5/std::tanh(2.0),previous=1;
    for(int beads : {16,32,64,128}) {
        double variance=md::variance(beads,1,4,1);
        double error=std::abs(expected-variance);
        REQUIRE(error<previous/3.9);
        previous=error;
    }
    REQUIRE(previous<0.0001);
}
