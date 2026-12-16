#include <metal_stdlib>
using namespace metal;
struct Params { uint w, h, count, steps; float radius, span; uint dots, orbital; float c, s; uint large; float halfDepth; };

// PCG3D, Jarzynski & Olano, Hash Functions for GPU Rendering (2020).
float3 uniform3(uint id) {
    uint3 v = uint3(id, 42, 17) * 1664525u + 1013904223u;
    v.x += v.y*v.z; v.y += v.z*v.x; v.z += v.x*v.y;
    v ^= v >> 16u;
    v.x += v.y*v.z; v.y += v.z*v.x; v.z += v.x*v.y;
    return (float3(v >> 9u)+0.5f) / 8388608.0f;
}

// Invert the radial CDF and sample an isotropic direction (Marsaglia, 1972).
// For 2p the polar cosine has density 3u²/2: invert its cubic CDF.
kernel void sampleCloud(device const float* cdf [[buffer(0)]], device float4* dots [[buffer(1)]],
                        constant uint& count [[buffer(2)]], constant float& radius [[buffer(3)]], constant uint& orbital [[buffer(4)]],
                        device const float* angles [[buffer(5)]], constant uint& intervals [[buffer(6)]],
                        uint id [[thread_position_in_grid]]) {
    float3 u = uniform3(id);
    uint lo = 0, hi = count;
    while (hi-lo>1) {
        uint mid = (lo+hi)/2;
        if (cdf[mid]<u.x) lo = mid; else hi = mid;
    }
    float r = (lo+(u.x-cdf[lo])/(cdf[hi]-cdf[lo])) * (radius/count);
    float z = 2*u.y-1, phi = 2*M_PI_F*u.z;
    if (orbital==1) z = copysign(pow(abs(z),1.0f/3),z);
    if (intervals==0 && orbital>=2) {
        // Conditional CDF over signed cosine, interpolated at sampled r.
        float f=(u.x-cdf[lo])/(cdf[hi]-cdf[lo]);
        uint left=0,right=256;
        float lower=0,upper=1;
        while (right-left>1) {
            uint mid=(left+right)/2;
            float value=mix(angles[lo*257+mid],angles[hi*257+mid],f);
            if (value<u.y) { left=mid; lower=value; }
            else { right=mid; upper=value; }
        }
        z=(left+(u.y-lower)/(upper-lower))/128-1;
    } else if (orbital>=2) {
        uint left=0,right=intervals;
        while (right-left>1) {
            uint mid=(left+right)/2;
            if (angles[mid]<abs(z)) left=mid; else right=mid;
        }
        float fraction=(abs(z)-angles[left])/(angles[right]-angles[left]);
        z=copysign((left+fraction)/intervals,z);
    }
    float2 transverse = sqrt(1-z*z) * float2(cos(phi),sin(phi));
    dots[id] = r * float4(transverse.x,z,transverse.y,0);
}

// The probability rank and direction of each particle stay fixed. Only
// the inverse radial CDF changes between frames, so no framewise resampling.
kernel void radialFlow(device const float* radii [[buffer(0)]], device float4* dots [[buffer(1)]],
                       constant uint& count [[buffer(2)]], uint id [[thread_position_in_grid]]) {
    float3 u=uniform3(id);
    float index=u.x*count;
    uint i=min(uint(index),count-1);
    float r=mix(radii[i],radii[i+1],index-i);
    float z=2*u.y-1, phi=2*M_PI_F*u.z;
    float2 xy=sqrt(1-z*z)*float2(cos(phi),sin(phi));
    dots[id]=r*float4(xy.x,z,xy.y,0);
}

// Fixed-point bilinear splats: the four weights always total 256.
kernel void splat(device const float4* dots [[buffer(0)]], device atomic_uint* counts [[buffer(1)]],
                  constant Params& p [[buffer(2)]], uint id [[thread_position_in_grid]]) {
    float3 point = dots[id].xyz;
    if (p.halfDepth>0 && abs(point.y*p.s+point.z*p.c)>p.halfDepth) return;
    float2 projected = float2(point.x,point.y*p.c-point.z*p.s);
    float2 pixel = projected*(p.w/p.span) + float2(p.w,p.h)*0.5f-0.5f;
    int2 base = int2(floor(pixel));
    uint2 f = uint2(round(fract(pixel)*16));
    for (uint y=0; y<2; ++y) for (uint x=0; x<2; ++x) {
        uint2 q = uint2(base+int2(x,y));
        uint weight = (x ? f.x : 16-f.x)*(y ? f.y : 16-f.y);
        if (q.x<p.w && q.y<p.h && weight)
            atomic_fetch_add_explicit(&counts[q.y*p.w+q.x],weight,memory_order_relaxed);
    }
}

// A hard-edged disc of radius four pixels contains 49 pixel centres.
// Divide the fixed-point unit exactly among them; no falloff or halo.
kernel void largeSplat(device const float4* dots [[buffer(0)]], device atomic_uint* counts [[buffer(1)]],
                       constant Params& p [[buffer(2)]], uint id [[thread_position_in_grid]]) {
    float3 point = dots[id].xyz;
    if (p.halfDepth>0 && abs(point.y*p.s+point.z*p.c)>p.halfDepth) return;
    float2 projected = float2(point.x,point.y*p.c-point.z*p.s);
    int2 center = int2(floor(projected*(p.w/p.span) + float2(p.w,p.h)*0.5f));
    constexpr uint unit = 256*4096;
    uint ordinal=0;
    for (int y=-4;y<=4;++y) for (int x=-4;x<=4;++x) {
        if (x*x+y*y>16) continue;
        uint2 q = uint2(center+int2(x,y));
        uint weight = unit/49 + uint(ordinal++ < unit%49);
        if (q.x<p.w && q.y<p.h)
            atomic_fetch_add_explicit(&counts[q.y*p.w+q.x],weight,memory_order_relaxed);
    }
}

// Both current projections are even in x and y. Only the smooth volume
// has this symmetry; the independently sampled particles must not be mirrored.
kernel void cloud(device const float* rho [[buffer(0)]], device float* linear [[buffer(1)]],
                  constant Params& p [[buffer(3)]], uint2 xy [[thread_position_in_grid]]) {
    float2 pos = (float2(xy)+0.5f - float2(p.w,p.h)*0.5f) * (p.span/p.w);
    float b2 = dot(pos,pos);
    float dz = p.radius/p.steps;
    float sum = 0;
    // Midpoints on the positive half of a symmetric orthographic ray.
    for (uint i=0; i<p.steps; ++i) {
        float z = (i+0.5f)*dz;
        float u = min(sqrt(b2+z*z)*(p.count/p.radius), float(p.count));
        uint k = min(uint(u), p.count-1);
        float density = mix(rho[k],rho[k+1],u-k);
        // Pair +z and -z. Cross terms in (y cos(angle) + z sin(angle))² cancel.
        if (p.orbital) density *= 3*(pos.y*pos.y*p.c*p.c + z*z*p.s*p.s)/(b2+z*z);
        sum += density;
    }
    uint index = xy.y*p.w + xy.x;
    float brightness = 2*dz*sum;
    uint right=p.w-1-xy.x, bottom=p.h-1-xy.y;
    linear[index] = brightness;
    linear[xy.y*p.w+right] = brightness;
    linear[bottom*p.w+xy.x] = brightness;
    linear[bottom*p.w+right] = brightness;
}

kernel void finish(device uchar4* pixels [[buffer(2)]], constant Params& p [[buffer(3)]],
                   device const uint* counts [[buffer(4)]], uint2 xy [[thread_position_in_grid]]) {
    uint index = xy.y*p.w+xy.x;
    uint weight = counts[index];
    if (!weight) {
        pixels[index] = uchar4(0,0,0,255);
        return;
    }
    float pitch = p.span/p.w;
    float brightness = float(weight)/(256.0f*p.dots*pitch*pitch);
    if (p.large) brightness /= 4096.0f;
    // Fixed logarithmic false colour; display values only, not the test signal.
    constexpr float3 ramp[] = {{0,0,0},{0.06,0.025,0.22},{0.36,0.07,0.62},
        {0.83,0.09,0.32},{1,0.4,0.08},{1,0.85,0.32},{1,1,0.98}};
    float t = clamp(log(1+(p.orbital==11 ? 1000.0f : p.orbital>=4 ? 3000.0f*pow(float(p.orbital-3),3.5f) : p.orbital==3 ? 210000 : p.orbital==2 ? 95000 : p.orbital ? 23000 : 3000)*brightness)*0.88f,0.0f,6.0f);
    uint j = min(uint(t),5u);
    float3 rgb = mix(ramp[j],ramp[j+1],t-j);
    float dither = uniform3(index).x - 0.5f;
    pixels[index] = uchar4(uchar3(clamp(255*rgb.bgr+0.5f+dither,0.0f,255.0f)),255);
}
