#pragma once
#include <cmath>
#include <stdexcept>

namespace hydrogen {
// Point Coulomb spectrum: Bethe & Salpeter, Quantum Mechanics of One- and
// Two-Electron Atoms, ch. II. CODATA 2022 alpha and electron rest energy.
// Positive binding in eV, k = |kappa| = j + 1/2. No recoil or QED.
inline double bindingEV(unsigned z, unsigned n, unsigned k) {
    constexpr double alpha = 7.2973525643e-3, restEV = 510998.95069;
    double a = z*alpha;
    if (!z || !k || k>n || a>=k) throw std::domain_error("Invalid Coulomb state");
    double ratio = a/(n-k+std::sqrt(double(k)*k-a*a));
    double s = std::hypot(1.0,ratio);
    // Rationalize 1 - 1/s to retain significant figures in weak fields.
    return restEV*ratio*ratio/(s*(1+s));
}

// Reduced-mass approximation (CODATA 2022 proton/electron mass ratio).
// Subtract h times the measured 1s Lamb shift, Niering et al., PRL 84, 5496
// (2000), 8172.874 MHz. This is not a full recoil or ab initio QED calculation.
inline double hydrogen1sEV() {
    return bindingEV(1,1,1)/(1+1/1836.152673426)-8172.874e6*4.135667696e-15;
}
}
