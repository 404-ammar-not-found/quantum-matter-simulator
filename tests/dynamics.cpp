#include <catch2/catch_test_macros.hpp>
#include "hydrogen/dynamics.hpp"
#include <iostream>
#include <cmath>

TEST_CASE("Finite elements recover field-free hydrogen and the sudden charge jump") {
    for (int cells : {20,40}) {
        auto s=hydrogen::channel(1,0,cells,100);
        auto p=hydrogen::channel(1,1,cells,100);
        auto he=hydrogen::channel(2,0,cells,100);
        double gap=p.energy[0]-s.energy[0];
        auto a=hydrogen::overlap(he,0,s,0,0);
        auto b=hydrogen::overlap(he,1,s,0,0);
        CAPTURE(cells,gap,a,b);
        CHECK(std::abs(gap-0.375)<1e-7);
        CHECK(std::abs(a*a-512.0/729)<1e-6);
        CHECK(std::abs(b*b-0.25)<1e-6);
        CHECK(std::abs(std::abs(hydrogen::overlap(p,0,s,0,1))-256.0/(81*std::sqrt(6.0)))<1e-6);
    }
}

TEST_CASE("Tritium spectral propagation conserves all populations") {
    for (int cells : {28,56}) {
        auto jump=hydrogen::jump(cells,240,5,8,4096,24);
        CAPTURE(cells,jump.ground,jump.second,jump.other,jump.escape,jump.maxDrift);
        REQUIRE(std::abs(jump.ground-512.0/729)<1e-6);
        REQUIRE(std::abs(jump.second-0.25)<1e-6);
        REQUIRE(std::abs(jump.other-0.021)<0.001);
        REQUIRE(std::abs(jump.escape-0.026)<0.001);
        REQUIRE(jump.maxDrift<1e-10);
        REQUIRE(jump.quantiles.front()[2048]>jump.quantiles[1][2048]);
    }
}

TEST_CASE("Split propagation conserves norm and excites 2p") {
    for (int steps : {400,800}) {
        auto result=hydrogen::pulse(16,4,60,40,steps,0.005);
        CAPTURE(steps,result.norm,result.excited);
        REQUIRE(std::abs(result.norm-1)<1e-10);
        REQUIRE(result.excited>0.001);
        REQUIRE(result.excited<0.002);
    }
}
