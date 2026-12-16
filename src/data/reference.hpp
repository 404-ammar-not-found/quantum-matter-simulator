#pragma once
#include <array>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace reference {
using Path=std::filesystem::path;
struct Water {
    // O,H,H per molecule; energies in hartree, positions in bohr.
    double binding, manyBody;
    std::vector<std::array<double,3>> positions;
};
std::vector<Water> water(const Path& xyz,int molecules);
struct ArgonFit {
    std::array<double,46> beta;
    std::array<double,41> linear;
    double energy(std::array<double,3> sidesBohr) const;
};
ArgonFit argon(const Path& file);
struct Isotope {
    int a,z,state=0;
    auto operator<=>(const Isotope&) const = default;
};
struct Mass {
    double atomicU, uncertaintyU, bindingKeVPerNucleon, bindingUncertaintyKeV;
    bool massEstimated,bindingEstimated;
};
struct Level {
    // Preserve limits, unknown values, qualifiers and branching uncertainties verbatim.
    std::string halfLife,unit,uncertainty,branches;
};
struct Nuclear {
    std::map<Isotope,Mass> masses;
    std::map<Isotope,Level> levels;
    Isotope mostBoundMeasured() const;
    // Isotope-level path only: no time evolution or daughter level feeding.
    std::vector<Isotope> dominantAlphaBetaPath(Isotope parent) const;
    std::vector<double> majorityPopulations(Isotope parent,double seconds,unsigned bits=256) const;
};
Nuclear nuclear(const Path& root);
}
