#pragma once
#include <vector>
namespace hydrogen {
// Atomic units. Columns of basis are reduced radial wavefunctions evaluated
// at common quadrature points with sqrt(weight) already applied.
struct Channel {
    std::vector<double> r,energy,basis;
};
Channel channel(int charge,int l,int cells,double box);
double overlap(const Channel& a,int i,const Channel& b,int j,int power);
struct Jump {
    double ground=0,second=0,other=0,escape=0,maxDrift=0;
    std::vector<std::vector<double>> quantiles;
};
Jump jump(int cells,double box,int frames,double duration,int intervals,double displayRadius);
struct PulseResult {double norm,excited;};
PulseResult pulse(int cells,int channels,double box,double duration,int steps,double peak);
}
