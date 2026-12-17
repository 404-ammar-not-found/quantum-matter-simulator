#pragma once
#include <cmath>
#include <vector>
#include <stdexcept>

namespace hydrogen {
// Szmytkowski, J. Math. Chem. 42 (2007), spherical spinors; DLMF §14.10.
// Ω(-κ) = -(σ·rhat)Ω(κ); spin-summed densities coincide. Use the member
// with l=|κ|-1. ±m_j also have identical densities. x = |cos θ| in [0,1].
// Associated Legendre function squared times (l-m)!/(l+m)!, DLMF §14.10.
inline double legendreSquared(int l, int order, double x) {
    if (order>l) return 0.0;
    double p=1, prev=0, scale=1;
    for (int i=1;i<=order;++i) p*=(2*i-1)*std::sqrt(1-x*x);
    for (int i=order+1;i<=l;++i) {
        double next=((2*i-1)*x*p-(i+order-1)*prev)/(i-order);
        prev=p;
        p=next;
    }
    for (int i=l-order+1;i<=l+order;++i) scale/=i;
    return scale*p*p;
}

inline double polarDensity(int kappa, int twiceMj, double x) {
    if (kappa==0 || kappa < -7 || kappa>7 || !(x>=0 && x<=1) ||
        twiceMj<=-2*std::abs(kappa) || twiceMj>=2*std::abs(kappa) || twiceMj%2==0)
        throw std::invalid_argument("Invalid angular state");
    int l=std::abs(kappa)-1, m=(std::abs(twiceMj)-1)/2;
    return (l+m+1)*legendreSquared(l,m,x)+(l-m)*legendreSquared(l,m+1,x);
}

// Cumulative integral over |cos θ| of a density with unit mean on [0,1].
template<class Density>
std::vector<double> integratePolar(Density density) {
    constexpr int count=16384;
    std::vector<double> cdf(count+1);
    double previous=density(0.0);
    for (int i=1;i<=count;++i) {
        double current=density(double(i)/count);
        cdf[i]=cdf[i-1]+(previous+current)/(2*count);
        previous=current;
    }
    if (std::abs(cdf.back()-1)>1e-6) throw std::runtime_error("Angular normalization failed");
    double mass=cdf.back();
    for (auto& value : cdf) value/=mass;
    return cdf;
}

inline std::vector<double> polarCDF(int kappa, int twiceMj) {
    return integratePolar([=](double x) { return polarDensity(kappa,twiceMj,x); });
}
}
