#include "reference.hpp"
#include <gmpxx.h>
#include <mpfr.h>
#include <cmath>
#include <stdexcept>

namespace reference {
namespace {
// Keep decimal half-lives in high precision. Use Julian years (365.25 days).
mpf_class seconds(const Level& l,unsigned bits) {
    static const std::map<std::string,std::string> units{
        {"us","0.000001"},{"ms","0.001"},{"s","1"},{"m","60"},{"h","3600"},
        {"d","86400"},{"y","31557600"},{"ky","31557600000"},{"My","31557600000000"},{"Gy","31557600000000000"}};
    if(l.halfLife.empty() || l.halfLife.find_first_not_of("0123456789.")!=std::string::npos)
        throw std::invalid_argument("Need a measured finite half-life");
    mpf_class t(l.halfLife,bits,10);
    if(t<=0) throw std::invalid_argument("Nonpositive half-life");
    t*=mpf_class(units.at(l.unit),bits,10);
    return t;
}
mpf_class survival(const mpf_class& elapsedHalfLives,unsigned bits) {
    // Below this threshold the omitted tail is smaller than 2^(-2*bits).
    if(elapsedHalfLives>2*bits) return mpf_class(0,bits);
    mpfr_t x;
    mpfr_init2(x,bits);
    mpfr_set_f(x,elapsedHalfLives.get_mpf_t(),MPFR_RNDN);
    mpfr_neg(x,x,MPFR_RNDN);
    mpfr_exp2(x,x,MPFR_RNDN);
    mpf_class out(0,bits);
    mpfr_get_f(out.get_mpf_t(),x,MPFR_RNDN);
    mpfr_clear(x);
    return out;
}
}

// Bateman (1910), Proc. Cambridge Philos. Soc. 15, 423. Initially a pure
// parent. Unit branching, distinct rates, stable endpoint. Time in seconds.
std::vector<double> Nuclear::majorityPopulations(Isotope parent,double time,unsigned bits) const {
    if(!(time>=0 && std::isfinite(time)) || bits<128 || bits>4096)
        throw std::invalid_argument("Invalid decay time or precision");
    auto path=dominantAlphaBetaPath(parent);
    if(time==0) {
        std::vector<double> initial(path.size());
        initial.front()=1;
        return initial;
    }
    std::vector<mpf_class> rate,exp;
    for(auto id:path) {
        mpf_class r(0,bits);
        if(levels.at(id).halfLife!="stbl") r=mpf_class(1,bits)/seconds(levels.at(id),bits);
        rate.push_back(r); // common ln(2) cancels from ratios
        exp.push_back(survival(r*time,bits));
    }
    std::vector<double> result;
    mpf_class sum(0,bits);
    for(size_t i=0;i<path.size();++i) {
        mpf_class value(0,bits);
        for(size_t j=0;j<=i;++j) {
            mpf_class term=exp[j];
            for(size_t k=0;k<=i;++k) if(k!=j) {
                if(rate[k]==rate[j]) throw std::invalid_argument("Repeated Bateman rate");
                term*=rate[k==i ? j : k]/(rate[k]-rate[j]);
            }
            value+=term;
        }
        if(value < -1e-30 || value>1+mpf_class(1e-30,bits)) throw std::runtime_error("Unstable Bateman evaluation");
        sum+=value;
        result.push_back(std::max(0.,value.get_d()));
    }
    if(abs(sum-1)>1e-30) throw std::runtime_error("Decay chain lost population");
    return result;
}
}
