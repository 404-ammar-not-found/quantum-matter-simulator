#pragma once
#include "hydrogen/angular.hpp"
#include <numbers>

namespace hydrogen {
// Schrödinger hydrogen eigenstate |n l m>, fixed point nucleus, atomic units.
// Griffiths & Schroeter, Introduction to Quantum Mechanics, 3rd ed., §4.2.
// ±m give the same density. The complex Y_lm makes it symmetric about the axis.
struct Orbital {
    double radius;             // grid extent, bohr
    std::vector<double> rho;   // spherical average, bohr^-3, uniform grid
    std::vector<double> polar; // CDF over |cos θ|
};

inline Orbital orbital(int n, int l, int m, unsigned intervals=16384) {
    if (n<1 || n>7 || l<0 || l>=n || std::abs(m)>l || !intervals)
        throw std::invalid_argument("Need 1<=n<=7, 0<=l<n, |m|<=l");
    Orbital out{n==1 ? 16.0 : 40.0*n, std::vector<double>(intervals+1), {}};
    double norm=std::pow(2.0/n,3)/(2*n); // times (n-l-1)!/(n+l)!
    for (int i=n-l;i<=n+l;++i) norm/=i;
    int k=n-l-1, a=2*l+1;
    for (unsigned i=0;i<=intervals;++i) {
        double x=2*out.radius*i/intervals/n;
        // Associated Laguerre recurrence, DLMF §18.9.
        double value=1, previous=0;
        for (int j=0;j<k;++j) {
            double next=((2*j+1+a-x)*value-(j+a)*previous)/(j+1);
            previous=value;
            value=next;
        }
        double radial=std::exp(-x/2)*std::pow(x,l)*value;
        out.rho[i]=norm*radial*radial/(4*std::numbers::pi);
    }
    out.polar=integratePolar([=](double x) { return (2*l+1)*legendreSquared(l,std::abs(m),x); });
    return out;
}
}
