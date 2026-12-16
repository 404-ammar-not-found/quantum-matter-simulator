#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#include "radial.hpp"
#include <cmath>
#include <array>
#include <stdexcept>

namespace hydrogen {
namespace {
// Cox–de Boor recurrence differentiated twice (de Boor, A Practical Guide
// to Splines, ch. IX). Only the six splines overlapping a cell are nonzero.
constexpr int degree = 5;
struct Jet { double value, first, second; };
using Basis = std::array<Jet,degree+1>;
Basis splines(const std::vector<double>& knots, int cell, double r) {
    Basis b{};
    b[degree].value=1;
    for (int d=1; d<=degree; ++d) {
        Basis next{};
        for (int j=degree-d+1; j<=degree; ++j) {
            int i=cell+j;
            double inv=1/(knots[i+d]-knots[i]);
            double t=(r-knots[i])*inv;
            auto [v,f,s]=b[j];
            next[j].value += t*v;
            next[j].first += t*f+inv*v;
            next[j].second += t*s+2*inv*f;
            next[j-1].value += (1-t)*v;
            next[j-1].first += (1-t)*f-inv*v;
            next[j-1].second += (1-t)*s-2*inv*f;
        }
        b=next;
    }
    return b;
}
struct Spinor { int index; double p,q,dp,dq; };
}

// Shabaev et al., PRL 93, 130405 (2004), dual kinetic balance, eqs. 20–21.
// Atomic units; subtract rest energy before assembling the pencil Hx = E Sx.
static std::vector<double> solve(unsigned charge, int kappa, unsigned cells,
                                 unsigned intervals, double radius, std::vector<State>* states, double rmsFm, bool schrodinger=false, unsigned maxN=7) {
    if (!charge || charge>92 || !kappa || std::abs(double(kappa))>7 || cells<16 || cells>512)
        throw std::invalid_argument("Unsupported radial grid or Coulomb channel");
    constexpr double alpha=7.2973525643e-3, c=1/alpha, hartreeEV=27.211386245981;
    double box=(states ? 320.0 : 160.0)/charge;
    if (states && (!intervals || intervals>1048576 || !(radius>0 && radius<=box)))
        throw std::invalid_argument("Invalid radial sampling grid");
    // Uniform charged sphere, Griffiths, Introduction to Electrodynamics §2.2.
    // R = sqrt(5/3) r_rms. CODATA 2022 bohr radius in fm.
    double edge=std::sqrt(5.0/3)*rmsFm/52917.7210544;
    if (!(edge>=0 && edge<box)) throw std::invalid_argument("Invalid nuclear radius");
    std::vector<double> knots(degree,0);
    unsigned inside=edge>0 ? cells/8 : 0;
    for (unsigned i=0;i<inside;++i) knots.push_back(edge*i/inside);
    // Put a knot at the sphere surface so quadrature never straddles it.
    double stretch=edge>0 ? 13.0 : 8.0;
    for (unsigned i=0;i<=cells-inside;++i)
        knots.push_back(edge+(box-edge)*std::expm1(stretch*i/(cells-inside))/std::expm1(stretch));
    knots.insert(knots.end(),degree,box);
    // Omit the endpoint splines so the primitive functions vanish at both ends.
    int size=cells+degree-2, n=schrodinger ? size : 2*size;
    std::vector<double> H(n*n), S(n*n), energies(n);
    // Positive abscissae and weights of 8-point Gauss–Legendre (DLMF §3.5).
    constexpr double x[]={0.1834346424956498,0.5255324099163290,0.7966664774136267,0.9602898564975363};
    constexpr double w[]={0.3626837833783620,0.3137066458778873,0.2223810344533745,0.1012285362903763};
    for (int cell=0; cell<int(cells); ++cell) {
        double left=knots[cell+degree], half=(knots[cell+degree+1]-left)/2;
        for (int g=0; g<4; ++g) for (int sign : {-1,1}) {
            double r=left+half*(1+sign*x[g]), weight=half*w[g], k=kappa/r;
            double potential = r<edge ? -double(charge)*(3-r*r/(edge*edge))/(2*edge) : -double(charge)/r;
            auto b=splines(knots,cell,r);
            Spinor basis[2*(degree+1)];
            int count=0;
            for (int j=0; j<=degree; ++j) {
                int i=cell+j-1;
                if (i<0 || i>=size) continue;
                auto [v,f,s]=b[j];
                if (schrodinger) {
                    basis[count++]={i,v,0,f,0};
                    continue;
                }
                double df=k*(f-v/r);
                basis[count++]={i,v,(f+k*v)/(2*c),f,(s+df)/(2*c)};
                basis[count++]={i+size,(f-k*v)/(2*c),v,(s-df)/(2*c),f};
            }
            for (int i=0; i<count; ++i) for (int j=0; j<count; ++j) {
                auto a=basis[i], b=basis[j];
                int index=a.index+n*b.index;
                double overlap=a.p*b.p+a.q*b.q;
                S[index]+=weight*overlap;
                // Reduced l=0 radial Schrödinger kinetic energy by parts
                // (Griffiths & Schroeter §4.2); same V and knots as Dirac.
                if (schrodinger) H[index]+=weight*(potential*overlap+0.5*a.dp*b.dp);
                else H[index]+=weight*(potential*overlap-2*c*c*a.q*b.q+
                    c*(a.p*(k*b.q-b.dq)+a.q*(k*b.p+b.dp)));
            }
        }
    }
    int type=1, length=64*n, info=0;
    std::vector<double> workspace(length);
    auto originalH=H, originalS=S;
    dsygv_(&type,"V","U",&n,H.data(),&n,S.data(),&n,energies.data(),workspace.data(),&length,&info);
    if (info) throw std::runtime_error("Dirac generalized eigensolve failed");
    std::vector<double> binding;
    // Recompute the Rayleigh quotient on each bound eigenvector. The full
    // spectrum spans the negative continuum, so absolute LAPACK errors can
    // otherwise dominate the small electronic binding energies.
    std::vector<int> columns;
    unsigned principal=std::abs(kappa)+(kappa>0);
    for (int level=0; level<n; ++level) {
        if (states && principal>maxN) break;
        if (energies[level]<=-c*c || energies[level]>=0) continue;
        const double* v=H.data()+n*level;
        double num=0, den=0;
        // Only overlapping B-splines contribute in either component block.
        for (int j=0; j<n; ++j) for (int block=0;block<n;block+=size) {
            int lo=block+std::max(0,j%size-degree), hi=block+std::min(size,j%size+degree+1);
            for (int i=lo; i<hi; ++i) {
                num += v[i]*originalH[i+n*j]*v[j];
                den += v[i]*originalS[i+n*j]*v[j];
            }
        }
        binding.push_back(-num/den*hartreeEV);
        if (states) {
            columns.push_back(level);
            states->push_back({principal++,binding.back(),radius/intervals,
                               std::vector<double>(intervals+1),std::vector<double>(intervals+1)});
        }
    }
    if (!states) return binding;
    // Evaluate each local basis once per r, then reuse it across the channel.
    int cell=0;
    for (unsigned t=1;t<=intervals;++t) {
        double r=radius*t/intervals;
        while (cell+1<int(cells) && r>=knots[cell+degree+1]) ++cell;
        auto b=splines(knots,cell,r);
        for (size_t j=0;j<columns.size();++j) {
            const double* v=H.data()+n*columns[j];
            double p=0,q=0;
            for (int l=0;l<=degree;++l) {
                int i=cell+l-1;
                if (i<0 || i>=size) continue;
                double f=b[l].value, d=b[l].first, kf=kappa*f/r;
                if (schrodinger) { p+=v[i]*f; continue; }
                p+=v[i]*f+v[i+size]*(d-kf)/(2*c);
                q+=v[i+size]*f+v[i]*(d+kf)/(2*c);
            }
            (*states)[j].p[t]=p;
            (*states)[j].q[t]=q;
        }
    }
    return binding;
}

State ionGround(unsigned cells,unsigned intervals,bool relativistic) {
    std::vector<State> states;
    solve(92,-1,cells,intervals,16.0/92,&states,5.8571,!relativistic,1);
    return std::move(states.at(0));
}

std::vector<double> radialLevels(unsigned charge, int kappa, unsigned cells, double rmsFm) {
    return solve(charge,kappa,cells,0,0,nullptr,rmsFm);
}

std::vector<State> spinors(unsigned charge, int kappa, unsigned cells, unsigned intervals, double radius, double rmsFm) {
    std::vector<State> states;
    solve(charge,kappa,cells,intervals,radius,&states,rmsFm);
    return states;
}
}
