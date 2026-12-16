#include <catch2/catch_test_macros.hpp>
#include "fewbody/h2.hpp"
#include <cmath>
#include <numbers>

TEST_CASE("Gaussian matrix elements have correct kinetic and Coulomb limits") {
    fewbody::Gaussian a{1,1,0,0,0},b{0.3,2,0.5,-0.7,0.2};
    auto same=fewbody::element(a,a,2);
    double expected=3-4*std::erf(std::sqrt(2.0))+2/std::sqrt(std::numbers::pi)+0.5;
    REQUIRE(std::abs(same.energy/same.overlap-expected)<1e-12);
    REQUIRE(std::abs(fewbody::element(a,b,2).energy-fewbody::element(b,a,2).energy)<1e-12);
}

TEST_CASE("Duplicate ECGs do not destabilize the generalized eigenproblem") {
    auto basis=fewbody::trialBasis(32,1.4011);
    double expected=fewbody::molecule(basis,1.4011);
    basis.push_back(basis.front());
    REQUIRE(std::abs(fewbody::molecule(basis,1.4011)-expected)<1e-12);
}

TEST_CASE("H2 variational basis improves with more correlated terms") {
    double previous=0;
    for(int count : {32,128}) {
        auto basis=fewbody::trialBasis(count,1.4011);
        double e=fewbody::molecule(basis,1.4011);
        CAPTURE(count,e);
        REQUIRE(e>=-1.174475932);
        REQUIRE(e<previous);
        previous=e;
    }
    REQUIRE(previous< -1.15);
}
