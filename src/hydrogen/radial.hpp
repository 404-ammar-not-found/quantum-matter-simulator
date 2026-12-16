#pragma once
#include <vector>
namespace hydrogen {
// P and Q are reduced radial amplitudes in bohr^(-1/2), sampled at i*dr.
struct State {
    unsigned n;
    double binding, dr;
    std::vector<double> p,q;
};
std::vector<State> spinors(unsigned charge, int kappa, unsigned cells, unsigned intervals, double radius, double rmsFm=0);
// 238U91+ 1s, uniform sphere with rms charge radius 5.8571 fm
// (Angeli & Marinova, Atomic Data and Nuclear Data Tables 99, 2013).
State ionGround(unsigned cells,unsigned intervals,bool relativistic);
// Positive binding energies (eV), deepest first. Zero rmsFm selects a point charge.
std::vector<double> radialLevels(unsigned charge, int kappa, unsigned cells, double rmsFm=0);
}
