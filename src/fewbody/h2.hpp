#pragma once
#include <vector>
namespace fewbody {
// Gaussian exp[-a|r1-z1|²-b|r2-z2|²-c|r1-r2|²], atomic units.
struct Gaussian {double a,b,c,z1,z2;};
struct Element {double overlap,energy;};
Element element(Gaussian f,Gaussian g,double separation);
double molecule(const std::vector<Gaussian>& basis,double separation);
std::vector<Gaussian> trialBasis(int count,double separation);
}
