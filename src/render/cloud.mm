#include "cloud.hpp"
#include <stdexcept>
#include <cmath>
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
    splat = compile(largeDots ? @"largeSplat" : @"splat");
    positions = [device newBufferWithLength:size_t(dots)*16 options:MTLResourceStorageModePrivate];
    if (!positions) throw std::runtime_error("Cannot allocate projected dots");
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
    [pass dispatchThreads:MTLSizeMake(dots,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
    [pass endEncoding];
    [job commit];
    [job waitUntilCompleted];
    if (!job || job.error) throw std::runtime_error("Metal sampling failed");
}

void Cloud::setRadii(const std::vector<float>& radii) {
    if (radii.size()<2 || !std::is_sorted(radii.begin(),radii.end()) || radii.front()<0)
        throw std::invalid_argument("Invalid radial quantiles");
    unsigned count=radii.size()-1;
    auto lut=[queue.device newBufferWithBytes:radii.data() length:radii.size()*4 options:MTLResourceStorageModeShared];
    if (!lut) throw std::runtime_error("Cannot allocate radial quantiles");
    auto job=[queue commandBuffer];
    auto pass=[job computeCommandEncoder];
    [pass setComputePipelineState:flow];
    [pass setBuffer:lut offset:0 atIndex:0];
    [pass setBuffer:positions offset:0 atIndex:1];
    [pass setBytes:&count length:sizeof(count) atIndex:2];
    [pass dispatchThreads:MTLSizeMake(dots,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
    [pass endEncoding];
    [job commit];
    [job waitUntilCompleted];
    if (!job || job.error) throw std::runtime_error("Metal radial flow failed");
}

void Cloud::draw(double widthBohr, unsigned steps, double angle, double halfDepth) {
    struct {
        unsigned w, h, count, steps;
        float radius, span;
        unsigned dots, orbital;
        float c, s; unsigned large; float halfDepth;
    } params = {width, height, unsigned(table.length/4 - 1), steps, radius, float(widthBohr),
                dots, orbital, float(std::cos(angle)), float(std::sin(angle)), largeDots, float(halfDepth)};
    auto job = [queue commandBuffer];
    if (dots) {
        auto clear = [job blitCommandEncoder];
        [clear fillBuffer:histogram range:NSMakeRange(0,histogram.length) value:0];
        [clear endEncoding];
        auto scatter = [job computeCommandEncoder];
        [scatter setComputePipelineState:splat];
        [scatter setBuffer:positions offset:0 atIndex:0];
        [scatter setBuffer:histogram offset:0 atIndex:1];
        [scatter setBytes:&params length:sizeof(params) atIndex:2];
        [scatter dispatchThreads:MTLSizeMake(dots,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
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
        [film setBytes:&params length:sizeof(params) atIndex:3];
        [film dispatchThreads:MTLSizeMake(width,height,1) threadsPerThreadgroup:MTLSizeMake(16,16,1)];
        [film endEncoding];
    }
    [job commit];
    [job waitUntilCompleted];
    if (!job || job.error) throw std::runtime_error("Metal draw failed");
}
