#pragma once
#include <cmath>
#include <numbers>
#include <vector>
#include <stdexcept>

namespace hydrogen {
// Fixed-nucleus Schrödinger ground state, atomic units. Griffiths & Schroeter,
// Introduction to Quantum Mechanics, 3rd ed., §4.2 (hydrogen atom).
inline constexpr double radius = 16; // bohr
inline constexpr double pRadius = 48; // bohr
// Griffiths & Schroeter §4.2: 2p (m=0) density = r² exp(-r) cos²(theta)/(32π).
// Store its spherical average; the angular multiplier 3 cos²(theta) has mean 1.
inline std::vector<double> density(unsigned intervals, bool twoP=false) {
    if (!intervals) throw std::invalid_argument("Empty radial grid");
    std::vector<double> rho(intervals + 1);
    for (unsigned i = 0; i <= intervals; ++i) {
        double r = (twoP ? pRadius : radius)*i/intervals;
        rho[i] = (twoP ? r*r*std::exp(-r)/96 : std::exp(-2*r))*std::numbers::inv_pi;
    }
    return rho; // electrons / bohr³
}
}
