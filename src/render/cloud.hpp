#pragma once
#import <Metal/Metal.h>
#include <vector>

class Cloud {
    id<MTLCommandQueue> queue;
    id<MTLComputePipelineState> pipeline, splat, finish, flow;
    id<MTLBuffer> table, raw, pixels, positions, histogram;
    unsigned width, height, dots;
    float radius;
    unsigned orbital;
    bool largeDots;
public:
    Cloud(const std::vector<double>& density, double radius, unsigned w, unsigned h, unsigned dotCount = 0, unsigned angularMode = 0, bool largeDots = false, const std::vector<double>& angular = {});
    const unsigned* weights() const { return static_cast<const unsigned*>(histogram.contents); }
    void setRadii(const std::vector<float>& radii);
    void draw(double widthBohr, unsigned steps, double angle = 0, double halfDepth = 0);
    const float* linear() const { return static_cast<const float*>(raw.contents); }
    void* bgra() const { return pixels.contents; }
};
