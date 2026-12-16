#include "helium.hpp"
#include <gmpxx.h>
#include <cmath>
#include <map>
#include <array>
#include <stdexcept>

namespace fewbody {
namespace {
using Real=mpf_class;
using Matrix=std::vector<Real>;
// Hylleraas, Z. Phys. 54, 347 (1929). In atomic units s=r1+r2,
// t=r1-r2, u=r12. The exchange-even sector allows 0<t<u<s.
// All integrals omit the same constant angular/volume factor.
struct Integrals {
    double alpha;
    std::map<std::array<int,3>,Real> cache;
    Real moment(int s,int t,int u) {
        auto key=std::array{s,t,u};
        if(auto it=cache.find(key);it!=cache.end()) return it->second;
        int power=s+t+u+2;
        Real value=1;
        for(int i=1;i<=power;++i) value*=i;
        for(int i=0;i<=power;++i) value/=2*alpha;
        value/=(t+1)*(u+t+2);
        cache.emplace(key,value);
        return value;
    }
    Real volume(int s,int t,int u) {
        return moment(s+2,t,u+1)-moment(s,t+2,u+1);
    }
    // Weak kinetic form 1/2 sum_i grad_i(f) dot grad_i(g), including
    // nonorthogonal s,u and t,u cross terms and the exponential derivative.
    Real hamiltonian(Term a,Term b) {
        int s=a.s+b.s,t=a.t+b.t,u=a.u+b.u;
        Real h=moment(s+2,t,u)-moment(s,t+2,u)-8*moment(s+1,t,u+1);
        h+=alpha*alpha*volume(s,t,u);
        if(s) h-=alpha*s*volume(s-1,t,u);
        if(a.s*b.s) h+=a.s*b.s*volume(s-2,t,u);
        if(a.t*b.t) h+=a.t*b.t*volume(s,t-2,u);
        if(a.u*b.u) h+=a.u*b.u*volume(s,t,u-2);
        if(u) {
            h-=alpha*u*(moment(s+1,t,u+1)-moment(s+1,t+2,u-1));
            h+=(a.s*b.u+b.s*a.u)*(moment(s,t,u+1)-moment(s,t+2,u-1));
            h+=(a.t*b.u+b.t*a.u)*(moment(s+2,t,u-1)-moment(s,t,u+1));
        }
        return h;
    }
};
}

// Fix electron one at +pin along the polar axis. Integrate |ψ|² over
// cos θ at each r to generate both the marginal and conditional CDF.
Conditional conditional(const Helium& state,int radial,int angles,double pin) {
    if (radial<2 || angles<2 || !(pin>0)) throw std::invalid_argument("Invalid helium sampling");
    Conditional out;
    out.density.resize(radial+1);
    out.cdf.resize((radial+1)*(angles+1));
    double mass=0,moment=0;
    for(int i=0;i<=radial;++i) {
        double r=8.0*i/radial,s=r+pin,t=r-pin;
        double coef[25]={},sp[25]={1},tp[25]={1};
        for(int k=1;k<=24;++k) { sp[k]=sp[k-1]*s; tp[k]=tp[k-1]*t; }
        int degree=0;
        for(size_t k=0;k<state.basis.size();++k) {
            auto b=state.basis[k];
            coef[b.u]+=state.coefficients[k]*sp[b.s]*tp[b.t];
            degree=std::max(degree,b.u);
        }
        double prev=0, sum=0, avg=0;
        auto row=out.cdf.data()+i*(angles+1);
        for(int j=0;j<=angles;++j) {
            double z=2.0*j/angles-1,u=std::sqrt(t*t+2*r*pin*(1-z)),v=coef[degree];
            for(int k=degree-1;k>=0;--k) v=v*u+coef[k];
            double weight=v*v;
            if (j) sum+=0.5*(weight+prev);
            row[j]=sum;
            avg+=weight*z*((j==0 || j==angles) ? 0.5 : 1);
            prev=weight;
        }
        if (!(sum>0)) throw std::runtime_error("Empty conditional density");
        for(int j=0;j<=angles;++j) row[j]/=sum;
        double density=sum*std::exp(-2*state.alpha*s)/angles;
        out.density[i]=density;
        mass+=r*r*density;
        moment+=r*r*r*density*avg/sum;
    }
    out.meanY=moment/mass;
    double norm=mass*4*std::acos(-1.0)*8/radial;
    for(auto& d:out.density) d/=norm;
    return out;
}

Helium helium(int degree,double alpha) {
    if(degree<0 || degree>24 || !(alpha>0)) throw std::invalid_argument("Invalid helium basis");
    mpf_set_default_prec(192);
    Helium state{0,alpha,{},{}};
    for(int d=0;d<=degree;++d) for(int t=0;t<=d;t+=2) for(int s=0;s<=d-t;++s)
        state.basis.push_back({s,t,d-s-t});
    int n=state.basis.size();
    Integrals integrals{alpha,{}};
    Matrix overlap(n*n),lower(n*n),x(n),y(n),rhs(n);
    // Shift below the spectrum. Cholesky is reused for inverse iteration.
    constexpr double shift=-2.903725;
    for(int i=0;i<n;++i) for(int j=0;j<=i;++j) {
        auto a=state.basis[i], b=state.basis[j];
        Real v=integrals.volume(a.s+b.s,a.t+b.t,a.u+b.u);
        overlap[i*n+j]=overlap[j*n+i]=v;
        Real h=integrals.hamiltonian(a,b)-shift*v;
        for(int k=0;k<j;++k) h-=lower[i*n+k]*lower[j*n+k];
        if(i==j) {
            if(h<=0) throw std::runtime_error("Hylleraas matrix lost positive definiteness");
            lower[i*n+j]=sqrt(h);
        } else lower[i*n+j]=h/lower[j*n+j];
    }
    x[0]=1;
    for(int iteration=0;iteration<12;++iteration) {
        for(int i=0;i<n;++i) {
            rhs[i]=0;
            for(int j=0;j<n;++j) rhs[i]+=overlap[i*n+j]*x[j];
            y[i]=rhs[i];
            for(int j=0;j<i;++j) y[i]-=lower[i*n+j]*y[j];
            y[i]/=lower[i*n+i];
        }
        for(int i=n-1;i>=0;--i) {
            for(int j=i+1;j<n;++j) y[i]-=lower[j*n+i]*y[j];
            y[i]/=lower[i*n+i];
        }
        Real eigenvalue=1/y[0];
        state.energy=shift+eigenvalue.get_d();
        for(int i=0;i<n;++i) x[i]=y[i]*eigenvalue;
    }
    for(auto& value:x) state.coefficients.push_back(value.get_d());
    return state;
}
}
