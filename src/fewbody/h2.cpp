#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#include "h2.hpp"
#include <cmath>
#include <algorithm>
#include <numbers>
#include <random>
#include <stdexcept>

namespace fewbody {
namespace {
// Gaussian convolution of 1/r with variance v per Cartesian component.
double coulomb(double d,double v) {
    return std::abs(d)<1e-10 ? std::sqrt(2/(std::numbers::pi*v)) : std::erf(d/std::sqrt(2*v))/d;
}
struct Pair {double x,y;};
Pair gradient(Gaussian g,double x,double y) {
    return {g.a*(x-g.z1)+g.c*(x-y),g.b*(y-g.z2)+g.c*(y-x)};
}
double exponent(Gaussian g,double x,double y) {
    return g.a*(x-g.z1)*(x-g.z1)+g.b*(y-g.z2)*(y-g.z2)+g.c*(x-y)*(x-y);
}
}
// Explicitly correlated Gaussian product theorem (Mitroy et al., Rev. Mod.
// Phys. 85, 693, 2013). Kinetic term from the gradient bilinear form.
Element element(Gaussian f,Gaussian g,double r) {
    double c=f.c+g.c, a=f.a+g.a+c,b=f.b+g.b+c, det=a*b-c*c;
    if (!(r>0 && a>0 && det>0)) throw std::invalid_argument("Nonintegrable Gaussian or invalid separation");
    double h=f.a*f.z1+g.a*g.z1, k=f.b*f.z2+g.b*g.z2;
    double x=(b*h+c*k)/det,y=(a*k+c*h)/det;
    double xx=b/(2*det), yy=a/(2*det), xy=c/(2*det);
    double s=std::pow(std::numbers::pi,3)/(det*std::sqrt(det))*std::exp(-exponent(f,x,y)-exponent(g,x,y));
    auto u=gradient(f,x,y),v=gradient(g,x,y);
    double trace=xx*((f.a+f.c)*(g.a+g.c)+f.c*g.c)+yy*((f.b+f.c)*(g.b+g.c)+f.c*g.c)
        -xy*(f.c*(g.a+g.b+2*g.c)+g.c*(f.a+f.b+2*f.c));
    double kinetic=2*(u.x*v.x+u.y*v.y+3*trace);
    double potential=1/r+coulomb(x-y,xx+yy-2*xy);
    for(double z : {-r/2,r/2}) potential-=coulomb(x-z,xx)+coulomb(y-z,yy);
    return {s,s*(kinetic+potential)};
}

std::vector<Gaussian> trialBasis(int count,double r) {
    std::mt19937 engine(12421);
    std::uniform_real_distribution<double> unit(0,1);
    std::vector<Gaussian> basis;
    for(int i=0;i<count;++i) {
        // Resolve the diffuse valence region as well as short nuclear and
        // pair cusps. High exponents are concentrated at the relevant cusp.
        if (i<128) {
            auto width=[&] {return std::exp(-3+7*unit(engine));};
            auto center=[&] {return r*(unit(engine)<0.6 ? 0.5 : unit(engine)*0.65);};
            basis.push_back({width(),width(),std::exp(-6+8*unit(engine)),center(),(i%4 ? -1 : 1)*center()});
        } else {
            double a=std::exp(-3+15*unit(engine)), b=std::exp(-3+5*unit(engine));
            double c=std::exp(-6+7*unit(engine));
            if(i%3==0) { a=std::exp(-3+4*unit(engine)); c=std::exp(-3+14*unit(engine)); }
            double x=a>3 ? 0.5 : unit(engine)*0.6;
            double y=b>3 ? 0.5 : unit(engine)*0.6;
            basis.push_back({a,b,c,r*x,(i%4 ? -1 : 1)*r*y});
        }
    }
    return basis;
}

double molecule(const std::vector<Gaussian>& basis,double r) {
    int n=basis.size();
    if (n<1 || n>4096) throw std::invalid_argument("Invalid ECG basis size");
    std::vector<double> h(n*n),s(n*n),e(n);
    for(int j=0;j<n;++j) for(int i=0;i<=j;++i) {
        auto g=basis[j];
        // Singlet exchange symmetry and gerade inversion parity. Applying the
        // projector to just one side suffices since it commutes with H.
        for(int inv : {-1,1}) for(bool swap : {false,true}) {
            auto t=g;
            if(swap) { std::swap(t.a,t.b); std::swap(t.z1,t.z2); }
            t.z1*=inv; t.z2*=inv;
            auto v=element(basis[i],t,r);
            h[i+n*j]+=v.energy;
            s[i+n*j]+=v.overlap;
        }
    }
    // Unit diagonal reduces the range of scales before Cholesky.
    std::vector<double> scale(n);
    for(int i=0;i<n;++i) scale[i]=1/std::sqrt(s[i+n*i]);
    for(int j=0;j<n;++j) for(int i=0;i<=j;++i) {
        h[i+n*j]*=scale[i]*scale[j];
        s[i+n*j]*=scale[i]*scale[j];
    }
    // Pivoted Cholesky of the normalized Gram matrix: discard numerically
    // dependent trials before solving. Preserve original rows for H and S.
    std::vector<double> residual(n,1),factors(n*n);
    std::vector<int> keep;
    auto index=[n](int i,int j){return std::min(i,j)+n*std::max(i,j);};
    for(int rank=0;rank<n;++rank) {
        int pivot=std::max_element(residual.begin(),residual.end())-residual.begin();
        if (residual[pivot]<1e-10) break;
        keep.push_back(pivot);
        auto column=factors.data()+rank*n;
        for(int i=0;i<n;++i) column[i]=s[index(i,pivot)];
        if (rank) cblas_dgemv(CblasColMajor,CblasNoTrans,n,rank,-1,factors.data(),n,
                              factors.data()+pivot,n,1,column,1);
        double root=std::sqrt(residual[pivot]);
        for(int i=0;i<n;++i) {
            column[i]/=root;
            residual[i]-=column[i]*column[i];
        }
        residual[pivot]=0;
    }
    if(keep.empty()) throw std::runtime_error("Empty independent ECG basis");
    int rank=keep.size();
    for(auto* matrix : {&h,&s}) {
        std::vector<double> selected(rank*rank);
        for(int j=0;j<rank;++j) for(int i=0;i<=j;++i)
            selected[i+rank*j]=(*matrix)[index(keep[i],keep[j])];
        matrix->swap(selected);
    }
    n=rank;
    int type=1,length=n*64,info=0;
    std::vector<double> work(length);
    dsygv_(&type,"N","U",&n,h.data(),&n,s.data(),&n,e.data(),work.data(),&length,&info);
    if(info) throw std::runtime_error("ECG generalized eigenproblem failed");
    return e.front();
}
}
