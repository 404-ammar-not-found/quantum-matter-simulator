#include "cloud.hpp"
#include <stdexcept>
#include <cmath>
#include <numbers>
#include <algorithm>

Cloud::Cloud(const std::vector<double>& density, double r, unsigned w, unsigned h, unsigned dotCount, unsigned angularMode, bool large, const std::vector<double>& angular)
    : width(w), height(h), dots(dotCount), radius(r), orbital(angularMode), largeDots(large) {
    auto device = MTLCreateSystemDefaultDevice();
    if (!device) throw std::runtime_error("No Metal device");
    queue = [device newCommandQueue];
    NSError* error = nil;
    NSString* source = [NSString stringWithContentsOfFile:@SHADER_PATH encoding:NSUTF8StringEncoding error:&error];
    if (!source) throw std::runtime_error(error.localizedDescription.UTF8String);
    auto library = [device newLibraryWithSource:source options:nil error:&error];
    if (!library) throw std::runtime_error(error.localizedDescription.UTF8String);
    auto compile = [&](NSString* name) {
        NSError* err = nil;
        auto state = [device newComputePipelineStateWithFunction:[library newFunctionWithName:name] error:&err];
        if (!state) throw std::runtime_error(err.localizedDescription.UTF8String);
        return state;
    };
    pipeline = compile(@"cloud");
    finish = compile(@"finish");
    flow = compile(@"radialFlow");
    std::vector<float> samples(density.begin(), density.end());
    table = [device newBufferWithBytes:samples.data() length:samples.size()*4 options:MTLResourceStorageModeShared];
    raw = [device newBufferWithLength:w*h*4 options:MTLResourceStorageModeShared];
    pixels = [device newBufferWithLength:w*h*4 options:MTLResourceStorageModeShared];
    histogram = [device newBufferWithLength:dots ? w*h*4 : 4 options:MTLResourceStorageModeShared];
    if (!queue || !table || !raw || !pixels || !histogram) throw std::runtime_error("Metal allocation failed");
    if (!dots) return;
    splat = compile(@"splat");
    solidSplat = compile(@"largeSplat");
    owner = compile(@"largeOwner");
    positions = [device newBufferWithLength:size_t(dots)*16 options:MTLResourceStorageModeShared];
    depth = [device newBufferWithLength:w*h*4 options:MTLResourceStorageModePrivate];
    owners = [device newBufferWithLength:w*h*4 options:MTLResourceStorageModePrivate];
    if (!positions || !depth || !owners) throw std::runtime_error("Cannot allocate projected dots");
    // Integrate the cached spherical density. Constant factors cancel on normalization.
    unsigned count = density.size()-1;
    std::vector<double> cdf(count+1);
    double previous = 0;
    for (unsigned i=1; i<=count; ++i) {
        double weight = density[i]*i*i;
        cdf[i] = cdf[i-1] + previous + weight;
        previous = weight;
    }
    if (!(cdf.back()>0)) throw std::runtime_error("Empty density");
    for (unsigned i=0; i<=count; ++i) samples[i] = cdf[i]/cdf.back();
    auto distribution = [device newBufferWithBytes:samples.data() length:samples.size()*4 options:MTLResourceStorageModeShared];
    if (!distribution) throw std::runtime_error("Cannot allocate sampling table");
    bool conditional=angular.size()==density.size()*257;
    size_t stride=conditional ? 257 : angular.size();
    if (orbital>=2 && stride<2) throw std::invalid_argument("Missing angular CDF");
    for(size_t i=0;i<angular.size();i+=stride) {
        auto begin=angular.begin()+i;
        if (*begin!=0 || begin[stride-1]!=1 || !std::is_sorted(begin,begin+stride))
            throw std::invalid_argument("Invalid angular CDF");
    }
    std::vector<float> polar(angular.begin(),angular.end());
    unsigned intervals=conditional ? 0 : angular.empty() ? 0 : angular.size()-1;
    auto angles = !angular.empty() ? [device newBufferWithBytes:polar.data() length:polar.size()*4 options:MTLResourceStorageModeShared] : distribution;
    if (!angles) throw std::runtime_error("Cannot allocate angular distribution");
    auto job = [queue commandBuffer];
    auto pass = [job computeCommandEncoder];
    [pass setComputePipelineState:compile(@"sampleCloud")];
    [pass setBuffer:distribution offset:0 atIndex:0];
    [pass setBuffer:positions offset:0 atIndex:1];
    [pass setBytes:&count length:sizeof(count) atIndex:2];
    [pass setBytes:&radius length:sizeof(radius) atIndex:3];
    [pass setBytes:&orbital length:sizeof(orbital) atIndex:4];
    [pass setBuffer:angles offset:0 atIndex:5];
    [pass setBytes:&intervals length:sizeof(intervals) atIndex:6];
    [pass setBuffer:table offset:0 atIndex:7];
    [pass dispatchThreads:MTLSizeMake(dots,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
    [pass endEncoding];
    [job commit];
    [job waitUntilCompleted];
    if (!job || job.error) throw std::runtime_error("Metal sampling failed");
    // Samples are independent, so the first million are enough for a percentile.
    auto sampled = static_cast<const float*>(positions.contents);
    std::vector<float> local(std::min(dots,1000000u));
    for (size_t i=0; i<local.size(); ++i) local[i] = sampled[4*i+3];
    auto nth = local.begin()+size_t(0.98*(local.size()-1));
    std::nth_element(local.begin(),nth,local.end());
    if (*nth>0) peak = *nth;
}

// Each quantile interval holds equal probability, so density is probability over
// shell volume, 4π(b³-a³)/3 (elementary geometry). Centred difference, bohr^-3.
std::vector<float> quantileDensity(const std::vector<float>& radii) {
    size_t n=radii.size()-1;
    std::vector<float> rho(n+1);
    for (size_t i=0; i<=n; ++i) {
        size_t lo=i ? i-1 : 0, hi=std::min(i+1,n);
        double a=radii[lo], b=radii[hi];
        rho[i]=double(hi-lo)/n/(4*std::numbers::pi/3*std::max(b*b*b-a*a*a,1e-12));
    }
    return rho;
}

void Cloud::setRadii(const std::vector<float>& radii) {
    if (radii.size()<2 || !std::is_sorted(radii.begin(),radii.end()) || radii.front()<0)
        throw std::invalid_argument("Invalid radial quantiles");
    unsigned count=radii.size()-1;
    auto lut=[queue.device newBufferWithBytes:radii.data() length:radii.size()*4 options:MTLResourceStorageModeShared];
    auto rho=quantileDensity(radii);
    auto local=[queue.device newBufferWithBytes:rho.data() length:rho.size()*4 options:MTLResourceStorageModeShared];
    if (!lut || !local) throw std::runtime_error("Cannot allocate radial quantiles");
    auto job=[queue commandBuffer];
    auto pass=[job computeCommandEncoder];
    [pass setComputePipelineState:flow];
    [pass setBuffer:lut offset:0 atIndex:0];
    [pass setBuffer:positions offset:0 atIndex:1];
    [pass setBytes:&count length:sizeof(count) atIndex:2];
    [pass setBuffer:local offset:0 atIndex:3];
    [pass dispatchThreads:MTLSizeMake(dots,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
    [pass endEncoding];
    [job commit];
    [job waitUntilCompleted];
    if (!job || job.error) throw std::runtime_error("Metal radial flow failed");
}

void Cloud::draw(double widthBohr, unsigned steps, double angle, double halfDepth, bool cutaway, const Peel& peel) {
    // Any cut needs opaque dots, or the far side would show through the opening.
    bool solid = largeDots || cutaway || peel.wedge>0 || peel.shell>0;
    struct {
        unsigned w, h, count, steps;
        float radius, span;
        unsigned dots, orbital;
        float c, s; unsigned large; float halfDepth; unsigned cutaway; float peak;
        float yawC, yawS, wedge, shell; unsigned upper, solid; int dotRadius;
    } params = {width, height, unsigned(table.length/4 - 1), steps, radius, float(widthBohr),
                dots, orbital, float(std::cos(angle)), float(std::sin(angle)), largeDots, float(halfDepth), cutaway, float(peak),
                float(std::cos(peel.yaw)), float(std::sin(peel.yaw)), float(peel.wedge), float(peel.shell), peel.upper, solid, largeDots ? 4 : 0};
    auto job = [queue commandBuffer];
    if (dots) {
        auto clear = [job blitCommandEncoder];
        [clear fillBuffer:histogram range:NSMakeRange(0,histogram.length) value:0];
        if (solid) for (id<MTLBuffer> b : {depth,owners}) [clear fillBuffer:b range:NSMakeRange(0,b.length) value:255];
        [clear endEncoding];
        auto scatter = [job computeCommandEncoder];
        [scatter setComputePipelineState:solid ? solidSplat : splat];
        [scatter setBuffer:positions offset:0 atIndex:0];
        [scatter setBuffer:histogram offset:0 atIndex:1];
        [scatter setBytes:&params length:sizeof(params) atIndex:2];
        if (solid) [scatter setBuffer:depth offset:0 atIndex:3];
        [scatter dispatchThreads:MTLSizeMake(dots,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
        if (solid) {
            [scatter setComputePipelineState:owner];
            [scatter setBuffer:owners offset:0 atIndex:1];
            [scatter dispatchThreads:MTLSizeMake(dots,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
        }
        [scatter endEncoding];
    }
    // The smooth reference projection is for numerical tests only.
    if (steps && orbital>1) throw std::invalid_argument("Reference projection supports s and 2p only");
    if (steps) {
        auto pass = [job computeCommandEncoder];
        [pass setComputePipelineState:pipeline];
        [pass setBuffer:table offset:0 atIndex:0];
        [pass setBuffer:raw offset:0 atIndex:1];
        [pass setBytes:&params length:sizeof(params) atIndex:3];
        [pass dispatchThreads:MTLSizeMake((width+1)/2,(height+1)/2,1) threadsPerThreadgroup:MTLSizeMake(16,16,1)];
        [pass endEncoding];
    }
    if (dots) {
        auto film = [job computeCommandEncoder];
        [film setComputePipelineState:finish];
        [film setBuffer:histogram offset:0 atIndex:4];
        [film setBuffer:pixels offset:0 atIndex:2];
        [film setBuffer:positions offset:0 atIndex:0];
        [film setBuffer:solid ? owners : histogram offset:0 atIndex:1];
        [film setBytes:&params length:sizeof(params) atIndex:3];
        [film dispatchThreads:MTLSizeMake(width,height,1) threadsPerThreadgroup:MTLSizeMake(16,16,1)];
        [film endEncoding];
    }
    [job commit];
    [job waitUntilCompleted];
    if (!job || job.error) throw std::runtime_error("Metal draw failed");
}
