#pragma once
#include <vector>
namespace fewbody {
struct Term { int s,t,u; };
struct Helium {
    double energy,alpha;
    std::vector<Term> basis;
    std::vector<double> coefficients;
};
struct Conditional {
    std::vector<double> density,cdf;
    double meanY;
};
Conditional conditional(const Helium& state,int radial,int angles,double pin);
Helium helium(int degree,double alpha);
}
