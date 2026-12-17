#pragma once
#import <Metal/Metal.h>
#include <vector>

// Local density (bohr^-3) at equal-probability radii (bohr).
std::vector<float> quantileDensity(const std::vector<float>& radii);

// Interactive orbit and peel, fixed to the atom. Angles in radians, shell in bohr.
// wedge removes that much azimuth around the polar axis; shell hides larger radii.
struct Peel { double yaw=0, wedge=0, shell=0; bool upper=true; };

class Cloud {
    id<MTLCommandQueue> queue;
    id<MTLComputePipelineState> pipeline, splat, solidSplat, finish, flow, owner;
    id<MTLBuffer> table, raw, pixels, positions, histogram, depth, owners;
    unsigned width, height, dots;
    float radius;
    unsigned orbital;
    bool largeDots;
    double peak = 1;
public:
    Cloud(const std::vector<double>& density, double radius, unsigned w, unsigned h, unsigned dotCount = 0, unsigned angularMode = 0, bool largeDots = false, const std::vector<double>& angular = {});
    const unsigned* weights() const { return static_cast<const unsigned*>(histogram.contents); }
    void setRadii(const std::vector<float>& radii);
    void draw(double widthBohr, unsigned steps, double angle = 0, double halfDepth = 0, bool cutaway = false, const Peel& peel = {});
    // Local density (bohr^-3) mapped to white in opaque views. Defaults to the
    // 98th percentile over samples; share one value between views to compare them.
    double whitePoint() const { return peak; }
    void setWhitePoint(double density) { peak = density; }
    const float* linear() const { return static_cast<const float*>(raw.contents); }
    void* bgra() const { return pixels.contents; }
};
