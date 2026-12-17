#include "render/cloud.hpp"
#include "hydrogen/one_s.hpp"
#include "hydrogen/angular.hpp"
#include <cmath>
#include <numbers>
#include <iostream>

// Independent Simpson quadrature through the analytic cloud, in bohr.
double reference(double b) {
    constexpr int n = 8192;
    constexpr double h = 24.0 / n;
    double sum = 0;
    for (int i = 0; i <= n; ++i) {
        int weight = (i == 0 || i == n) ? 1 : (i % 2 ? 4 : 2);
        sum += weight * std::exp(-2 * std::hypot(b, i*h));
    }
    return 2 * h * sum / (3 * std::numbers::pi);
}

// For 1s, <r²> = 3 bohr² by radial integration. Isotropy gives <x²+y²> = 2.
bool checkDots() {
    constexpr unsigned w = 512, n = 1000000;
    Cloud cloud(hydrogen::density(16384), hydrogen::radius, w, w, n);
    cloud.draw(32, 256);
    auto counts = cloud.weights();
    std::vector<unsigned> first(counts, counts+w*w);
    double mass = 0, moment = 0, inner = 0;
    for (unsigned i=0; i<w*w; ++i) {
        double x = (i%w+0.5-w/2)/16, y = (i/w+0.5-w/2)/16;
        auto pixel=static_cast<const unsigned char*>(cloud.bgra())+4*i;
        if (!counts[i] && (pixel[0] || pixel[1] || pixel[2])) return false;
        double prob = counts[i]/(256.0*n);
        mass += prob;
        moment += prob*(x*x+y*y);
        if (std::abs(x)<1 && std::abs(y)<1) inner += prob - cloud.linear()[i]/256;
    }
    std::cout << "Dot mass: " << mass << ", second moment: " << moment
              << ", central probability difference: " << inner << '\n';
    cloud.draw(32,0,0,0.5);
    double kept=0;
    for (unsigned i=0;i<w*w;++i) {
        if (counts[i]>first[i]) return false;
        kept+=counts[i]/(256.0*n);
    }
    // Integrating exp(-2r)/π outside |z|<=a gives (1+a)exp(-2a).
    if (std::abs(kept-(1-1.5/std::numbers::e))>0.003) return false;
    cloud.draw(11, 256);
    cloud.draw(32, 256);
    return std::abs(mass-1)<1e-10 && std::abs(moment-2)<0.02 && std::abs(inner)<0.003
        && std::equal(first.begin(),first.end(),cloud.weights());
}

// By isotropy a cut through the nucleus keeps half of 1s, whatever its tilt. The cut
// face shows the dense core (near white); without it, outer violet dots cover the core.
bool checkCutaway() {
    constexpr unsigned w=512, n=200000;
    Cloud cloud(hydrogen::density(16384),hydrogen::radius,w,w,n,0,true);
    double kept[2], green[2];
    for (bool cut : {false,true}) {
        cloud.draw(40,0,0,0,cut);
        double mass=0, sum=0;
        for (unsigned i=0;i<w*w;++i) {
            mass+=cloud.weights()[i]/(1048576.0*n);
            auto pixel=static_cast<const unsigned char*>(cloud.bgra())+4*i;
            if (bool(pixel[0] || pixel[1] || pixel[2]) != bool(cloud.weights()[i])) return false;
            if (std::abs(int(i%w)-int(w/2))<4 && std::abs(int(i/w)-int(w/2))<4) sum+=pixel[1]/49.0;
        }
        kept[cut]=mass; green[cut]=sum;
    }
    std::cout << "Cutaway keeps " << kept[1] << " of " << kept[0] << ", core green " << green[0] << " -> " << green[1] << '\n';
    // Uniform quantile ranks of a uniform unit ball, r=(i/n)^(1/3): density 3/(4 pi).
    std::vector<float> radii;
    for (int i=0;i<=1000;++i) radii.push_back(std::cbrt(i/1000.0));
    for (float rho : quantileDensity(radii))
        if (std::abs(rho*4*std::numbers::pi/3-1)>1e-3) return false;
    // Atom-fixed peel, 1s: a 180 degree upper wedge removes a quarter at any camera angle.
    // Within r=a the probability is 1-exp(-2a)(1+2a+2a^2).
    for (auto [peel,expected] : {std::pair{Peel{0.7,std::numbers::pi,0,true},0.75}, {Peel{2,std::numbers::pi,0,false},0.5},
                                 {Peel{0,0,1.5,true},1-8.5*std::exp(-3)}}) {
        cloud.draw(40,0,0.4,0,false,peel);
        double mass=0;
        for (unsigned i=0;i<w*w;++i) mass+=cloud.weights()[i]/(1048576.0*n);
        std::cout << "Peel keeps " << mass << ", expected " << expected << '\n';
        if (std::abs(mass-expected)>0.005) return false;
    }
    return std::abs(kept[0]-1)<1e-4 && std::abs(kept[1]-0.5)<0.005 && green[1]>green[0]+80;
}

bool checkOrbital() {
    constexpr unsigned w=513, n=1000000;
    Cloud cloud(hydrogen::density(16384,true),hydrogen::pRadius,w,w,n,true);
    // Side-on 2p has a nodal line. End-on, integral z² exp(-|z|)/(32π) = 1/(8π).
    for (double angle : {0.0, std::numbers::pi/2}) {
        cloud.draw(w/8.0,512,angle);
        double center = cloud.linear()[w*w/2];
        double moment=0, mass=0;
        for (unsigned i=0; i<w*w; ++i) {
            double y = (double(i/w)-w/2)/8;
            double prob = cloud.weights()[i]/(256.0*n);
            moment += prob*y*y;
            mass += cloud.linear()[i]/64;
        }
        std::cout << "2p center: " << center << ", mass: " << mass << ", y²: " << moment << '\n';
        // <r²>=30, <cos² θ>=3/5 under the 2p angular distribution.
        if (std::abs(center-(angle==0 ? 0 : 1/(8*std::numbers::pi)))>1e-6 ||
            std::abs(moment-(angle==0 ? 18 : 6))>0.12 || std::abs(mass-1)>1e-5) return false;
    }
    return true;
}

// Integration of the spinor angular distributions gives <cos² θ>=7/15 and 1/9.
// Use the same spherical 1s radial fixture (<r²>=3) to isolate the angular sampler.
bool checkSpinAngles() {
    constexpr unsigned w=513, n=1000000;
    for (unsigned orbital : {2u,3u}) {
        auto cdf=orbital==2 ? hydrogen::polarCDF(2,1) : hydrogen::polarCDF(-4,7);
        Cloud cloud(hydrogen::density(16384),hydrogen::radius,w,w,n,orbital,false,cdf);
        cloud.draw(32,0);
        double moment=0;
        for (unsigned i=0; i<w*w; ++i) {
            double y=(double(i/w)-w/2)*32/w;
            moment+=cloud.weights()[i]*y*y/(256.0*n);
        }
        double expected=orbital==2 ? 7.0/5 : 1.0/3;
        std::cout << "Angular sampler " << orbital << ": y² = " << moment << '\n';
        if (std::abs(moment-expected)>0.01) return false;
    }
    return true;
}

int main() { @autoreleasepool {
    if (!checkSpinAngles()) return 1;
    // Uniform unit ball weighted by (1-y). Since <y²>_ball=1/5, the
    // signed first moment is -1/5 and reverses after a half turn.
    {
        constexpr unsigned w=256,n=1000000;
        std::vector<double> cdf;
        for(int i=0;i<=1024;++i) for(int j=0;j<=256;++j) {
            double r=i/1024.0,z=j/128.0-1;
            cdf.push_back((z+1)/2+r*(1-z*z)/4);
        }
        Cloud cloud(std::vector<double>(1025,1),1,w,w,n,11,false,cdf);
        for(double angle : {0.0,std::numbers::pi}) {
            cloud.draw(2.5,0,angle);
            double mean=0;
            for(unsigned i=0;i<w*w;++i)
                mean+=(i/w+0.5-w/2)*2.5/w*cloud.weights()[i]/(256.0*n);
            std::cout << "Conditional mean y: " << mean << '\n';
            if(std::abs(mean+0.2*std::cos(angle))>0.002) return 1;
        }
    }
    if (!checkOrbital()) return 1;
    // A single large particle must cover more than a bilinear footprint, at unit mass.
    Cloud single(hydrogen::density(16384),hydrogen::radius,256,256,1,false,true);
    single.draw(32,256);
    unsigned mass=0, covered=0;
    for (unsigned i=0;i<256*256;++i) {
        mass += single.weights()[i];
        covered += single.weights()[i]>0;
        auto pixel=static_cast<const unsigned char*>(single.bgra())+4*i;
        if (bool(pixel[0] || pixel[1] || pixel[2]) != bool(single.weights()[i])) return 1;
        if (single.weights()[i] && std::abs(double(single.weights()[i])-1048576.0/49)>1) return 1;
        if (single.linear()[i]!=single.linear()[256*256-1-i]) return 1;
    }
    if (mass!=256*4096 || covered!=49) return 1;
    if (!checkDots()) return 1;
    if (!checkCutaway()) return 1;
    double previous = 1;
    for (unsigned steps : {256u, 512u}) {
        Cloud cloud(hydrogen::density(steps*32), hydrogen::radius, 257, 1);
        cloud.draw(257.0/32, steps);
        double error = 0;
        for (int x = 0; x < 257; ++x) {
            if (!std::isfinite(cloud.linear()[x])) return 1;
            error = std::max(error, std::abs(cloud.linear()[x] - reference((x-128)/32.0)));
        }
        std::cout << steps << " samples: max absolute error = " << error << " / bohr²\n";
        if (!std::isfinite(error) || error >= previous/3) return 1;
        previous = error;
    }
    return previous < 0.00022 ? 0 : 1;
}}
