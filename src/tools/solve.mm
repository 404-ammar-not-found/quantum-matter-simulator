#include "scene.hpp"
#include "hydrogen/one_s.hpp"
#include <iostream>
#include "hydrogen/radial.hpp"
#include "hydrogen/dirac.hpp"
#include "hydrogen/angular.hpp"
#include "hydrogen/orbital.hpp"
#include "hydrogen/dynamics.hpp"
#include "fewbody/helium.hpp"

static NSArray* numbers(const std::vector<double>& values) {
    auto result = [NSMutableArray arrayWithCapacity:values.size()];
    for (double x : values) [result addObject:@(x)];
    return result;
}

// Bethe & Salpeter, ch. II: the spherical average is (P²+Q²)/(4πr²).
// Angular dependence is sampled separately; only the j=1/2 states are isotropic.
static std::vector<double> dirac(const Scene& scene, unsigned cells, unsigned intervals, NSMutableDictionary* metadata) {
    auto states=hydrogen::spinors(1,scene.kappa,cells,intervals,scene.radius);
    unsigned k=std::abs(scene.kappa);
    const auto& s=states.at(scene.principal-k-(scene.kappa>0));
    if (s.n!=scene.principal || std::abs(s.binding/hydrogen::bindingEV(1,s.n,k)-1)>(cells==128 ? 1e-7 : 1e-10))
        throw std::runtime_error("Dirac energy validation failed");
    std::vector<double> rho(intervals+1);
    double mass=0;
    for (unsigned i=1;i<=intervals;++i) {
        double r=i*s.dr, prob=s.p[i]*s.p[i]+s.q[i]*s.q[i];
        rho[i]=prob/(4*std::numbers::pi*r*r);
        mass+=prob*s.dr;
    }
    if (!(std::abs(mass-1)<1e-8)) throw std::runtime_error("Dirac normalization failed; increase intervals");
    // The point-Coulomb density is singular at zero. The sampler multiplies
    // this placeholder by r²=0; it is not a physical value at the origin.
    rho[0]=rho[1];
    if (metadata) {
        metadata[@"binding_eV"]=@(s.binding);
        metadata[@"cells"]=@(cells);
        metadata[@"kappa"]=@(scene.kappa);
        metadata[@"n"]=@(scene.principal);
        metadata[@"twice_mj"]=@(scene.twiceMj);
        if (scene.angularMode>=2) metadata[@"polar_cdf"]=numbers(hydrogen::polarCDF(scene.kappa,scene.twiceMj));
        metadata[@"mass"]=@(mass);
        metadata[@"P"]=numbers(s.p);
        metadata[@"Q"]=numbers(s.q);
    }
    return rho;
}

// Store dimensionless density in coordinates x=Zr (r in bohr). Both panels
// share scaling, exposure and random quantiles; the camera changes neither model.
static void comparison(unsigned intervals, NSMutableDictionary* record) {
    record[@"method"]=@"1s Schroedinger and DKB Dirac, fixed uniform charge sphere";
    record[@"rms_fm"]=@5.8571;
    record[@"Z"]=@92;
    record[@"radius_scaled"]=@16;
    record[@"cells"]=@256;
    for (bool rel : {false,true}) {
        auto s=hydrogen::ionGround(256,intervals,rel);
        auto coarse=hydrogen::ionGround(128,intervals/2,rel);
        double mass=0,mean=0;
        std::vector<double> rho(intervals+1);
        for(unsigned i=1;i<=intervals;++i) {
            double prob=s.p[i]*s.p[i]+s.q[i]*s.q[i], r=i*s.dr;
            mass+=prob*s.dr;
            mean+=prob*s.dr*r;
            rho[i]=prob/(4*std::numbers::pi*r*r*92*92*92);
        }
        double delta=std::abs(s.binding-coarse.binding);
        if (!(std::abs(mass-1)<1e-7 && delta<0.05)) throw std::runtime_error("Ion convergence failed");
        rho.front()=rho[1];
        record[rel ? @"right" : @"left"]=@{@"density_scaled":numbers(rho), @"binding_eV":@(s.binding),
            @"mean_bohr":@(mean), @"delta_eV":@(delta), @"mass":@(mass)};
    }
}

static void solveHydrogen(const Scene& scene, NSMutableDictionary* record);

int main(int argc, char** argv) { @autoreleasepool {
    try {
        if (argc != 2) throw std::runtime_error("usage: solve scene.json");
        Scene scene(argv[1]);
        if(scene.water) throw std::invalid_argument("Use build/train_water --export-validation for water scenes");
        auto record=[NSMutableDictionary dictionary];
        record[@"version"]=scene.version;
        record[@"intervals"]=@(scene.intervals);
        if (scene.helium) {
            auto low=fewbody::helium(14,3),high=fewbody::helium(16,3);
            if (!(std::abs(high.energy+2.903724377034)<1e-9 && high.energy<low.energy))
                throw std::runtime_error("Helium benchmark failed");
            auto check=fewbody::conditional(low,scene.intervals/2,128,0.8);
            auto table=fewbody::conditional(high,scene.intervals,256,0.8);
            if (!(std::abs(check.meanY-table.meanY)<0.001)) throw std::runtime_error("Conditional refinement failed");
            [record addEntriesFromDictionary:@{@"method":@"Hylleraas, infinite nuclear mass", @"degree":@16,@"alpha":@3,
                @"energy_Ha":@(high.energy),@"delta_Ha":@(low.energy-high.energy),@"pin_bohr":@0.8,
                @"mean_y":@(table.meanY),@"delta_y":@(std::abs(check.meanY-table.meanY)), @"radius_bohr":@8,
                @"density_bohr_minus3":numbers(table.density),@"polar_cdf":numbers(table.cdf)}];
        } else if (scene.tritium) {
            unsigned frames=number(scene.data,@"frames",1200);
            if (scene.intervals>65536 || frames<2) throw std::invalid_argument("Invalid tritium sampling grid");
            auto coarse=hydrogen::jump(48,240,frames,16,scene.intervals/2,16);
            auto fine=hydrogen::jump(96,240,frames,16,scene.intervals,16);
            if (!(fine.maxDrift<1e-10 && std::abs(fine.ground-512.0/729)<1e-6 && std::abs(fine.second-0.25)<1e-6))
                throw std::runtime_error("Charge jump validation failed");
            auto rows=[NSMutableArray arrayWithCapacity:frames];
            double delta=0;
            for(unsigned i=0;i<frames;++i) {
                [rows addObject:numbers(fine.quantiles[i])];
                delta=std::max(delta,std::abs(fine.quantiles[i][scene.intervals/2]-coarse.quantiles[i][scene.intervals/4]));
            }
            [record addEntriesFromDictionary:@{@"method":@"sudden charge jump, FE-DVR spectral propagation",
                @"cells":@96,@"box_bohr":@240,@"duration_au":@16,@"ground":@(fine.ground),@"second":@(fine.second),
                @"escape":@(fine.escape),@"max_drift":@(fine.maxDrift),@"median_delta":@(delta),@"quantiles":rows}];
        } else if (scene.comparison) comparison(scene.intervals,record);
        else solveHydrogen(scene,record);
        NSData* bytes = [NSJSONSerialization dataWithJSONObject:record options:0 error:nil];
        [NSFileManager.defaultManager createDirectoryAtPath:@"cache" withIntermediateDirectories:YES attributes:nil error:nil];
        if (![bytes writeToFile:scene.cache atomically:YES]) throw std::runtime_error("Cannot save cache");
        std::cout << scene.cache.UTF8String << '\n';
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}}

static void solveHydrogen(const Scene& scene, NSMutableDictionary* record) {
        int n = scene.orbital ? number(scene.data,@"n",7) : scene.twoP ? 2 : 1;
        double radius = scene.principal ? scene.radius : scene.twoP ? hydrogen::pRadius : hydrogen::radius;
        if (scene.orbital) {
            auto state=hydrogen::orbital(n,scene.l,scene.m,scene.intervals);
            radius=state.radius;
            record[@"polar_cdf"]=numbers(state.polar);
        }
        auto rho = scene.orbital ? hydrogen::orbital(n,scene.l,scene.m,scene.intervals).rho : scene.principal ? dirac(scene,256,scene.intervals,record) : hydrogen::density(scene.intervals,scene.twoP);
        auto coarse = scene.orbital ? hydrogen::orbital(n,scene.l,scene.m,scene.intervals/2).rho : scene.principal ? dirac(scene,128,scene.intervals/2,nil) : hydrogen::density(scene.intervals/2,scene.twoP);
        double delta = 0;
        for (size_t i=0; i<rho.size(); ++i) {
            if (scene.principal && i==0) continue;
            double u = double(i)*(coarse.size()-1)/scene.intervals;
            size_t k = std::min(size_t(u),coarse.size()-2);
            delta = std::max(delta, std::abs(rho[i]-std::lerp(coarse[k],coarse[k+1],u-k)));
        }
        if (!scene.principal) {
            record[@"n"]=@(n);
            record[@"l"]=@(scene.orbital ? scene.l : scene.twoP);
            record[@"m"]=@(scene.m);
            record[@"energy_Ha"]=@(-0.5/(n*n));
        }
        [record addEntriesFromDictionary:@{@"version":scene.version,
            @"method":scene.principal ? @"Dirac DKB quintic splines, fixed point proton" : @"analytic Schrodinger, fixed proton",
            @"state":scene.data[@"system"], @"intervals":@(scene.intervals),
            @"radius_bohr":@(radius),
            @"max_coarse_difference_bohr_minus3":@(delta), @"density_bohr_minus3":numbers(rho)}];
        std::cout << "Max density change " << delta << " bohr^-3\n";
}
