#pragma once
#include <cmath>
#include <numbers>
#include <vector>
#include <complex>
#include <stdexcept>

namespace md {
// Atomic units, hbar=1. Ring polymer Hamiltonian and exact free spring
// propagation: Ceriotti et al., J. Chem. Phys. 133, 124104 (2010).
inline double frequency(int k,int beads,double beta) {
    return 2*beads*std::sin(std::numbers::pi*k/beads)/beta;
}
inline std::pair<double,std::vector<double>> springs(const std::vector<double>& x,double mass,double beta) {
    if (x.empty() || !(mass>0 && beta>0)) throw std::invalid_argument("Invalid ring");
    int n=x.size();
    double stiffness=mass*(n/beta)*(n/beta),energy=0;
    std::vector<double> force(n);
    for(int i=0;i<n;++i) {
        int j=(i+1)%n;
        double dx=x[i]-x[j];
        energy+=0.5*stiffness*dx*dx;
        force[i]-=stiffness*dx;
        force[j]+=stiffness*dx;
    }
    return {energy,force};
}
// Reference 1D transform; each Cartesian component evolves independently.
inline void freeStep(std::vector<double>& x,std::vector<double>& p,double mass,double beta,double dt) {
    using Complex=std::complex<double>;
    if (x.empty() || x.size()!=p.size() || !(mass>0 && beta>0)) throw std::invalid_argument("Invalid ring state");
    int n=x.size();
    std::vector<double> y(n),q(n);
    for(int k=0;k<n;++k) {
        double w=frequency(k,n,beta),c=std::cos(w*dt),s=std::sin(w*dt);
        Complex a=0,b=0;
        double angle=2*std::numbers::pi*k/n;
        for(int i=0;i<n;++i) {
            auto phase=std::polar(1.0,-angle*i);
            a+=phase*x[i]; b+=phase*p[i];
        }
        auto u=c*a+(k==0 ? dt : s/w)*b/mass;
        auto v=c*b-mass*w*s*a;
        for(int i=0;i<n;++i) {
            auto phase=std::polar(1.0,angle*i);
            y[i]+=(phase*u).real()/n;
            q[i]+=(phase*v).real()/n;
        }
    }
    x.swap(y); p.swap(q);
}
// Gaussian thermal average of the harmonic normal modes, not a trajectory.
inline double variance(int beads,double mass,double beta,double omega) {
    if (beads<1 || !(mass>0 && beta>0 && omega>0)) throw std::invalid_argument("Invalid oscillator");
    double result=0;
    for(int k=0;k<beads;++k) {
        double w=frequency(k,beads,beta);
        result+=1/(beta*mass*(omega*omega+w*w));
    }
    return result;
}
}
