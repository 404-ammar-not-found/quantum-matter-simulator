#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#include "dynamics.hpp"
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>

namespace hydrogen {
namespace {
// Gauss-Lobatto-Legendre finite-element DVR, Rescigno & McCurdy,
// Phys. Rev. A 62, 032706 (2000). Dirichlet endpoints, shared bridge nodes.
constexpr int degree=8;
struct Rule {
    double x[9]={-1,-0.8997579954114602,-0.6771862795107377,-0.3631174638261782,
                  0,0.3631174638261782,0.6771862795107377,0.8997579954114602,1};
    double w[9], kinetic[9][9]={};
    Rule() {
        double p[9], d[9][9]={};
        for (int i=0;i<=degree;++i) {
            double a=1,b=x[i];
            for(int l=2;l<=degree;++l) {
                double next=((2*l-1)*x[i]*b-(l-1)*a)/l;
                a=b; b=next;
            }
            p[i]=b;
            w[i]=2/(degree*(degree+1)*b*b);
        }
        for(int i=0;i<=degree;++i) for(int j=0;j<=degree;++j) if(i!=j) {
            d[i][j]=p[i]/(p[j]*(x[i]-x[j]));
            d[i][i]-=d[i][j];
        }
        for(int i=0;i<=degree;++i) for(int j=0;j<=degree;++j)
            for(int k=0;k<=degree;++k) kinetic[i][j]+=0.5*w[k]*d[k][i]*d[k][j];
    }
};
using Complex=std::complex<double>;
}

Channel channel(int charge,int l,int cells,double box) {
    if (charge<1 || l<0 || cells<2 || cells>256 || !(box>0)) throw std::invalid_argument("Invalid channel");
    static const Rule rule;
    int n=cells*degree-1;
    Channel out;
    out.r.resize(n); out.energy.resize(n); out.basis.resize(n*n);
    std::vector<double> weight(n);
    double left=0;
    for (int cell=0;cell<cells;++cell) {
        double right=box*std::pow((cell+1.0)/cells,2), half=(right-left)/2;
        for (int i=0;i<=degree;++i) {
            int a=degree*cell+i-1;
            if (a<0 || a>=n) continue;
            out.r[a]=left+half*(1+rule.x[i]);
            weight[a]+=half*rule.w[i];
            for(int j=0;j<=degree;++j) {
                int b=degree*cell+j-1;
                if (b>=0 && b<n) out.basis[a+n*b]+=rule.kinetic[i][j]/half;
            }
        }
        left=right;
    }
    // Coulomb radial Hamiltonian, Griffiths & Schroeter §4.2.
    for(int i=0;i<n;++i) {
        for(int j=std::max(0,i-degree);j<=std::min(n-1,i+degree);++j)
            out.basis[i+n*j]/=std::sqrt(weight[i]*weight[j]);
        double r=out.r[i];
        out.basis[i+n*i]+=l*(l+1)/(2*r*r)-charge/r;
    }
    int length=64*n,info=0;
    std::vector<double> work(length);
    dsyev_("V","U",&n,out.basis.data(),&n,out.energy.data(),work.data(),&length,&info);
    if (info) throw std::runtime_error("Channel diagonalization failed");
    return out;
}

double overlap(const Channel& a,int i,const Channel& b,int j,int power) {
    if (a.r!=b.r || i<0 || j<0 || i>=a.r.size() || j>=b.r.size()) throw std::invalid_argument("Incompatible states");
    size_t n=a.r.size();
    double value=0;
    for(size_t k=0;k<n;++k) value+=a.basis[i*n+k]*b.basis[j*n+k]*std::pow(a.r[k],power);
    return value;
}

// Sudden approximation, e.g. Griffiths & Schroeter §11.3. Expand the
// original ground state in the full discretized daughter s-wave spectrum.
Jump jump(int cells,double box,int frames,double duration,int intervals,double displayRadius) {
    if (frames<2 || intervals<2 || displayRadius<=0 || displayRadius>box) throw std::invalid_argument("Invalid jump grid");
    auto initial=channel(1,0,cells,box), daughter=channel(2,0,cells,box);
    int n=initial.r.size();
    Jump out;
    std::vector<double> amplitude(n);
    std::vector<Complex> psi(n);
    for(int j=0;j<n;++j) {
        amplitude[j]=overlap(daughter,j,initial,0,0);
        double p=amplitude[j]*amplitude[j];
        if(j==0) out.ground=p;
        else if(j==1) out.second=p;
        else if(daughter.energy[j]<0) out.other+=p;
        else out.escape+=p;
    }
    for(int f=0;f<frames;++f) {
        double time=duration*f/(frames-1);
        std::fill(psi.begin(),psi.end(),Complex{});
        for(int j=0;j<n;++j) {
            Complex a=amplitude[j]*std::polar(1.0,-time*daughter.energy[j]);
            for(int i=0;i<n;++i) psi[i]+=a*daughter.basis[i+j*n];
        }
        // Recover populations from the evolved vector, not just phase factors.
        double mass=0;
        for(auto z:psi) mass+=std::norm(z);
        out.maxDrift=std::max(out.maxDrift,std::abs(1-mass));
        for(int j=0;j<n;++j) {
            Complex a=0;
            for(int i=0;i<n;++i) a+=psi[i]*daughter.basis[i+n*j];
            out.maxDrift=std::max(out.maxDrift,std::abs(std::norm(a)-amplitude[j]*amplitude[j]));
        }
        // Cumulative probabilities centered at quadrature nodes. Inverting
        // this CDF transports fixed probability ranks under spherical flow.
        auto& row=out.quantiles.emplace_back(intervals+1);
        int i=0;
        double cumulative=0;
        for(int k=1;k<=intervals;++k) {
            double probability=double(k)/intervals;
            while(i<n && cumulative+0.5*std::norm(psi[i])<probability) cumulative+=std::norm(psi[i++]);
            if (i==n) { row[k]=box; continue; }
            double lo=i ? cumulative-0.5*std::norm(psi[i-1]) : 0;
            double hi=cumulative+0.5*std::norm(psi[i]);
            row[k]=std::lerp(i ? initial.r[i-1] : 0,initial.r[i],(probability-lo)/(hi-lo));
        }
    }
    return out;
}

PulseResult pulse(int cells,int channels,double box,double duration,int steps,double peak) {
    if (channels<2 || channels>64 || steps<1 || !(duration>0)) throw std::invalid_argument("Invalid pulse");
    double dt=duration/steps;
    std::vector<Channel> radial;
    for(int l=0;l<channels;++l) radial.push_back(channel(1,l,cells,box));
    int n=radial[0].r.size();
    std::vector<Complex> psi(n*channels),phase(n*channels),temp(n),upper(channels);
    for(int i=0;i<n;++i) psi[i]=radial[0].basis[i];
    for(int l=0;l<channels;++l) for(int i=0;i<n;++i)
        phase[l*n+i]=std::polar(1.0,-dt*radial[l].energy[i]);
    // m=0 dipole selection rule (DLMF §14.10); Cayley half-step
    // (Crank & Nicolson, 1947) solved tridiagonally at each radius.
    std::vector<double> link(channels);
    for(int l=1;l<channels;++l) link[l]=l/std::sqrt(4.0*l*l-1);
    std::vector<Complex> rhs(channels),inverse(channels,1.0);
    auto kick=[&](double field) {
        for(int i=0;i<n;++i) {
            Complex factor(0,dt*field*radial[0].r[i]/4);
            // (I+A)^-1(I-A) = 2(I+A)^-1 - I.
            rhs[0]=psi[i];
            for(int l=1;l<channels;++l) {
                Complex off=factor*link[l];
                upper[l]=off*inverse[l-1];
                inverse[l]=1.0/(1.0-off*upper[l]);
                rhs[l]=(psi[l*n+i]-off*rhs[l-1])*inverse[l];
            }
            for(int l=channels-1;l>=0;--l) {
                if(l+1<channels) rhs[l]-=upper[l+1]*rhs[l+1];
                psi[l*n+i]=2.0*rhs[l]-psi[l*n+i];
            }
        }
    };
    for(int step=0;step<steps;++step) {
        double t=(step+0.5)*dt, envelope=std::sin(std::numbers::pi*t/duration);
        double field=peak*envelope*envelope*std::cos(0.375*t);
        kick(field);
        for(int l=0;l<channels;++l) {
            const double* u=radial[l].basis.data();
            auto x=psi.data()+l*n;
            // Real eigenvectors act identically on the two contiguous rows
            // (real, imaginary) of the standard complex<double> layout.
            auto in=reinterpret_cast<double*>(x);
            auto out=reinterpret_cast<double*>(temp.data());
            cblas_dgemm(CblasColMajor,CblasNoTrans,CblasNoTrans,2,n,n,
                        1,in,2,u,n,0,out,2);
            for(int j=0;j<n;++j) temp[j]*=phase[l*n+j];
            cblas_dgemm(CblasColMajor,CblasNoTrans,CblasTrans,2,n,n,
                        1,out,2,u,n,0,in,2);
        }
        kick(field);
    }
    double norm=0;
    for(auto x:psi) norm+=std::norm(x);
    Complex excited=0;
    for(int i=0;i<n;++i) excited+=radial[1].basis[i]*psi[n+i];
    return {norm,std::norm(excited)};
}
}
