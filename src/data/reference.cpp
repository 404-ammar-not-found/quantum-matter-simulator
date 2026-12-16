#include "reference.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace reference {
namespace {
void require(bool ok,const Path& file) {
    if(!ok) throw std::runtime_error("Missing or malformed reference data: "+file.string());
}
std::string field(const std::string& line,size_t start,size_t width) {
    if(start>=line.size()) return {};
    auto s=line.substr(start,width);
    auto first=s.find_first_not_of(" \r");
    return first==std::string::npos ? "" : s.substr(first,s.find_last_not_of(" \r")-first+1);
}
double number(std::string value) {
    // AME2026 uses # in place of the decimal point for extrapolations.
    std::replace(value.begin(),value.end(),'#','.');
    size_t used=0;
    double x=std::stod(value,&used);
    if(used!=value.size() || !std::isfinite(x)) throw std::runtime_error("Bad AME numeric field");
    return x;
}
}

std::vector<Water> water(const Path& xyz,int molecules) {
    // Zhu & Paesani, JCTC 21, 6950 (2025), MB-Fit XYZ convention.
    // CODATA 2022 Bohr radius and Hartree energy; thermochemical kcal.
    constexpr double bohrAngstrom=0.529177210544, kcalMolHa=4184/(6.02214076e23*4.3597447222060e-18);
    std::ifstream in(xyz);
    require(in.good() && (molecules==2 || molecules==3),xyz);
    std::vector<Water> result;
    std::string line;
    auto row=[&](auto&... values) {
        require(bool(std::getline(in,line)),xyz);
        std::istringstream stream(line);
        require(bool((stream >> ... >> values)) && (stream>>std::ws).eof(),xyz);
    };
    while(std::getline(in,line)) {
        require(line==std::to_string(3*molecules),xyz);
        auto& sample=result.emplace_back();
        row(sample.binding,sample.manyBody);
        require(std::isfinite(sample.binding) && std::isfinite(sample.manyBody),xyz);
        sample.binding*=kcalMolHa;
        sample.manyBody*=kcalMolHa;
        sample.positions.resize(3*molecules);
        for(int i=0;i<3*molecules;++i) {
            char atom;
            auto& r=sample.positions[i];
            row(atom,r[0],r[1],r[2]);
            require(atom==(i%3 ? 'H':'O'),xyz);
            for(double& x:r) {x/=bohrAngstrom; require(std::isfinite(x),xyz);}
        }
    }
    require(in.eof() && !result.empty(),xyz);
    return result;
}

ArgonFit argon(const Path& file) {
    // Cencek et al. DOI 10.1021/jp4018579.s001, Ar3.f initab ordering.
    std::ifstream in(file);
    std::string line;
    for(int i=0;i<3;++i) std::getline(in,line);
    require(line.find("46 nonlinear parameters")!=std::string::npos,file);
    auto block=[&](auto& values) {
        int index=0;
        for(int i=0;i<values.size();++i)
            require(bool(in>>index>>values[i]) && index==i+1 && std::isfinite(values[i]),file);
    };
    ArgonFit fit;
    block(fit.beta);
    std::getline(in>>std::ws,line);
    require(line=="linear parameters",file);
    block(fit.linear);
    require((in>>std::ws).eof(),file);
    return fit;
}

Nuclear nuclear(const Path& root) {
    Nuclear data;
    auto nu=root/"nubase_1.mas26",ame=root/"mass_1.mas26";
    std::ifstream levels(nu),masses(ame);
    std::string line;
    // Fixed columns from Kondev et al. CPC 50, 120001 (2026), file header.
    while(std::getline(levels,line)) {
        if(line.starts_with('#')) continue;
        Isotope id{std::stoi(field(line,0,3)),std::stoi(field(line,4,3)),std::stoi(field(line,7,1))};
        Level level{field(line,69,9),field(line,78,2),field(line,81,7),field(line,119,90)};
        require(data.levels.emplace(id,level).second,nu);
    }
    require(levels.eof() && !data.levels.empty(),nu);
    // Huang et al. CPC 50, 120002/120003 (2026), unrounded AME file format.
    for(int i=0;i<36;++i) std::getline(masses,line);
    require(line.find("micro-u")!=std::string::npos,ame);
    while(std::getline(masses,line)) {
        Isotope id{std::stoi(field(line,14,5)),std::stoi(field(line,9,5))};
        auto micro=field(line,110,13),binding=field(line,54,13);
        Mass m{number(field(line,106,3))+1e-6*number(micro),1e-6*number(field(line,123,12)),
               number(binding),number(field(line,68,10)),micro.find('#')!=std::string::npos,binding.find('#')!=std::string::npos};
        require(data.levels.contains(id) && data.masses.emplace(id,m).second,ame);
    }
    require(masses.eof() && !data.masses.empty(),ame);
    return data;
}

std::vector<Isotope> Nuclear::dominantAlphaBetaPath(Isotope parent) const {
    std::vector<Isotope> path;
    for(;;) {
        if(std::find(path.begin(),path.end(),parent)!=path.end())
            throw std::runtime_error("Cyclic nuclear path");
        path.push_back(parent);
        const auto& level=levels.at(parent);
        if(level.halfLife=="stbl") return path;
        // NUBASE BR percentages. Require an absolute majority; never infer
        // the dominant mode from ordering, bounds, or isotopic abundance.
        std::istringstream modes(level.branches);
        std::string item;
        bool alpha=false,beta=false;
        while(std::getline(modes,item,';')) {
            if(!item.starts_with("A=") && !item.starts_with("B-=")) continue;
            double percent;
            std::istringstream value(item.substr(item.find('=')+1));
            if(value>>percent && percent>50 && percent<=100) {
                if(item[0]=='A') alpha=true; else beta=true;
            }
        }
        if(alpha==beta) throw std::runtime_error("No unique majority alpha/beta-minus branch");
        // Conservation of A and Z: Krane, Introductory Nuclear Physics, chs. 8–9.
        parent=alpha ? Isotope{parent.a-4,parent.z-2} : Isotope{parent.a,parent.z+1};
    }
}

Isotope Nuclear::mostBoundMeasured() const {
    const Mass* best=nullptr;
    Isotope result{};
    for(auto& [id,m]:masses) if(!m.bindingEstimated && !m.massEstimated &&
        (!best || m.bindingKeVPerNucleon>best->bindingKeVPerNucleon)) {
        best=&m;
        result=id;
    }
    if(!best) throw std::runtime_error("No measured AME masses");
    return result;
}
}
