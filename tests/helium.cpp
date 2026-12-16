#include "fewbody/helium.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>

TEST_CASE("Pinned helium suppresses the second electron on the same side") {
    auto s=fewbody::helium(14,3);
    REQUIRE(std::abs(s.energy+2.903724377034)<1e-9);
    auto table=fewbody::conditional(s,256,128,0.8);
    REQUIRE(table.meanY<0);
    REQUIRE(table.cdf[32*129+64]>0.5);
    REQUIRE(table.cdf[32*129+128]==1);
}

TEST_CASE("Hylleraas variational energy decreases toward helium ground state") {
    // Pekeris, Phys. Rev. 112, 1649 (1958), infinite nuclear mass.
    double previous=-2.8;
    for(int degree : {2,4,6,8}) {
        auto state=fewbody::helium(degree,2.0);
        CAPTURE(degree,state.energy);
        REQUIRE(state.energy>=-2.903724377035);
        REQUIRE(state.energy<previous);
        previous=state.energy;
    }
    REQUIRE(std::abs(previous+2.903724377034)<1e-6);
}
