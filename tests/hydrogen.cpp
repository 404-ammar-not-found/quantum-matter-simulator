#include <catch2/catch_test_macros.hpp>
#include "hydrogen/one_s.hpp"
#include <cmath>
#include <numbers>
#include "hydrogen/dirac.hpp"
#include "hydrogen/radial.hpp"
#include "hydrogen/angular.hpp"
#include "hydrogen/orbital.hpp"

TEST_CASE("Schroedinger orbitals: normalization, mean radius and closed forms") {
    for (int n=1;n<=7;++n) for (int l=0;l<n;++l) {
        auto s=hydrogen::orbital(n,l,l);
        double mass=0, mean=0, dr=s.radius/(s.rho.size()-1);
        for (size_t i=0;i<s.rho.size();++i) {
            double r=i*dr, p=4*std::numbers::pi*r*r*s.rho[i]*dr;
            mass+=p; mean+=p*r;
        }
        CAPTURE(n,l,mass,mean);
        CHECK(std::abs(mass-1)<1e-8);
        CHECK(std::abs(mean-(3*n*n-l*(l+1))/2.0)<1e-5); // Griffiths & Schroeter, §4.2
    }
    auto one=hydrogen::orbital(1,0,0);
    auto analytic=hydrogen::density(16384);
    for (size_t i=0;i<analytic.size();++i) REQUIRE(std::abs(one.rho[i]-analytic[i])<1e-14);
    for (double x : {0.0,0.3,1.0})
        CHECK(std::abs(5*hydrogen::legendreSquared(2,0,x)-5*std::pow(3*x*x-1,2)/4)<1e-13);
    REQUIRE_THROWS(hydrogen::orbital(2,2,0));
    REQUIRE_THROWS(hydrogen::orbital(3,1,2));
}

TEST_CASE("Spinor angular probability: closed forms and addition theorem") {
    for (int i=0;i<=100;++i) {
        double x=i/100.0;
        CHECK(std::abs(hydrogen::polarDensity(2,1,x)-(1+3*x*x)/2)<1e-13);
        CHECK(std::abs(hydrogen::polarDensity(-4,7,x)-35*std::pow(1-x*x,3)/16)<1e-13);
        for (int k=1;k<=7;++k) {
            double sum=0;
            for (int m=1;m<2*k;m+=2) sum+=hydrogen::polarDensity(-k,m,x);
            CHECK(std::abs(sum-k)<1e-12);
        }
    }
    for (int k=1;k<=7;++k) for (int m=1;m<2*k;m+=2) {
        auto cdf=hydrogen::polarCDF(k,m);
        REQUIRE(cdf.front()==0);
        REQUIRE(cdf.back()==1);
        REQUIRE(std::is_sorted(cdf.begin(),cdf.end()));
    }
    REQUIRE_THROWS(hydrogen::polarCDF(1,3));
    REQUIRE_THROWS(hydrogen::polarCDF(-2,2));
}

TEST_CASE("Dual kinetic balance radial energies converge to point Coulomb levels") {
    for (int kappa : {-1, 1, -2}) {
        for (unsigned cells : {48u,96u}) {
            auto levels = hydrogen::radialLevels(1,kappa,cells);
            unsigned first = kappa>0 ? kappa+1 : -kappa;
            REQUIRE(levels.size() >= 2);
            for (unsigned i=0; i<2; ++i) {
                double exact = hydrogen::bindingEV(1,first+i,std::abs(kappa));
                double relative = std::abs(levels[i]/exact-1);
                CAPTURE(kappa,cells,i,levels[i],exact,relative);
                REQUIRE(relative < (cells==48 ? 1e-6 : 1e-10));
            }
        }
    }
}

TEST_CASE("All 49 hydrogen Dirac channels through n=7 have normalized radial spinors") {
    for (int k=-7; k<=6; ++k) {
        if (!k) continue;
        for (unsigned cells : {128u,256u}) {
            auto states=hydrogen::spinors(1,k,cells,32768,320);
            unsigned first=std::abs(k)+(k>0);
            REQUIRE(states.size()==8-first);
            for (auto& state : states) {
                double mass=0, small=0, mean=0;
                for (size_t i=0;i<state.p.size();++i) {
                    double prob=(state.p[i]*state.p[i]+state.q[i]*state.q[i])*state.dr;
                    mass+=prob;
                    mean+=prob*i*state.dr;
                    small+=state.q[i]*state.q[i]*state.dr;
                }
                auto exact=hydrogen::bindingEV(1,state.n,std::abs(k));
                double relative=std::abs(state.binding/exact-1);
                CAPTURE(k,cells,state.n,mass,mean,small,relative);
                CHECK(relative<(cells==128 ? 1e-7 : 1e-10));
                CHECK(std::abs(mass-1)<1e-8);
                // Coulomb virial theorem: <beta> = E_total / (mc²).
                CHECK(std::abs(small-exact/(2*510998.95069))<1e-10);
                if (state.n==2 && k==-1) {
                    CHECK(std::abs(mean-6)<0.001);
                    CHECK(state.p[190]*state.p[220]<0);
                }
            }
        }
    }
}

TEST_CASE("Finite charge lowers the uranium 1s binding; hydrogen agrees with spectroscopy") {
    double previous=0;
    for (unsigned cells : {128u,256u}) {
        double binding=hydrogen::radialLevels(92,-1,cells,5.8571).at(0);
        double shift=hydrogen::bindingEV(92,1,1)-binding;
        CAPTURE(cells,binding,shift);
        // Shabaev et al., PRA 57, 4235 (1998): finite-size shift around 198 eV.
        CHECK(std::abs(shift-198)<3);
        if (previous) CHECK(std::abs(previous-binding)<0.05);
        previous=binding;
    }
    CHECK(std::abs(hydrogen::hydrogen1sEV()-13.5984346)<1.0e-6);
}

TEST_CASE("Uranium comparison uses the same finite charge in both calculations") {
    for (bool relativistic : {false,true}) {
        auto s=hydrogen::ionGround(128,32768,relativistic);
        double norm=0,mean=0;
        for(size_t i=0;i<s.p.size();++i) {
            double weight=(s.p[i]*s.p[i]+s.q[i]*s.q[i])*s.dr;
            norm+=weight;
            mean+=i*s.dr*92*weight;
        }
        CAPTURE(norm,mean,s.binding);
        REQUIRE(std::abs(norm-1)<1e-7);
        REQUIRE(std::abs(mean-(relativistic ? 1.245 : 1.5))<0.01);
        REQUIRE(std::abs(s.binding-(relativistic ? 132081 : 115160))<30);
    }
}

TEST_CASE("Numerical 2p fine structure and point uranium benchmarks") {
    for (unsigned cells : {128u,256u}) {
        auto pHalf=hydrogen::radialLevels(1,1,cells).at(0);
        auto pThreeHalves=hydrogen::radialLevels(1,-2,cells).at(0);
        // CODATA 2022: eV / h in GHz.
        double GHz=(pHalf-pThreeHalves)*241798.9242;
        double uranium=hydrogen::radialLevels(92,-1,cells).at(0);
        CAPTURE(cells,GHz,uranium);
        CHECK(std::abs(GHz-10.95)<0.005);
        CHECK(std::abs(uranium-132300)<50);
    }
}

TEST_CASE("Point nucleus Dirac reference energies and 2p fine structure") {
    using hydrogen::bindingEV;
    REQUIRE(std::abs(bindingEV(1,1,1)-13.605874258)<1e-8);
    REQUIRE(std::abs(bindingEV(92,1,1)-132300)<50);
    double GHz = (bindingEV(1,2,1)-bindingEV(1,2,2))*241798.9242;
    REQUIRE(std::abs(GHz-10.95)<0.005);
    REQUIRE_THROWS(bindingEV(138,1,1));
    REQUIRE_THROWS(bindingEV(1,1,2));
}

TEST_CASE("2p spherical average integrates to one electron with mean radius 5 bohr") {
    for (unsigned n : {8192u,16384u}) {
        auto table = hydrogen::density(n,true);
        double dr = hydrogen::pRadius/n, mass=0, mean=0;
        for (unsigned i=0; i<=n; ++i) {
            double r = i*dr, weight = table[i]*4*std::numbers::pi*r*r*dr;
            mass += weight;
            mean += r*weight;
        }
        REQUIRE(table.front()==0);
        REQUIRE(std::abs(mass-1)<1e-10);
        REQUIRE(std::abs(mean-5)<1e-9);
    }
}

TEST_CASE("1s density integrates to one electron, not one per radial shell") {
    const auto table = hydrogen::density(16384);
    REQUIRE(table.size() == 16385);
    REQUIRE(std::abs(table.front() - std::numbers::inv_pi) < 1e-14);
    double mass = 0;
    const double dr = hydrogen::radius / (table.size()-1);
    for (size_t i = 0; i < table.size(); ++i) {
        double r = i * dr;
        mass += 4 * std::numbers::pi * r*r * table[i] * dr;
    }
    REQUIRE(std::abs(mass - 1) < 1e-9);
}
