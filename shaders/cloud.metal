#include <metal_stdlib>
using namespace metal;
struct Params { uint w, h, count, steps; float radius, span; uint dots, orbital; float c, s; uint large; float halfDepth; uint cutaway; float peak;
    float yawC, yawS, wedge, shell; uint upper, solid; int dotRadius; };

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
                        device const float* angles [[buffer(5)]], constant uint& intervals [[buffer(6)]], device const float* rho [[buffer(7)]],
                        uint id [[thread_position_in_grid]]) {
    float3 u = uniform3(id);
    uint lo = 0, hi = count;
    while (hi-lo>1) {
        uint mid = (lo+hi)/2;
        if (cdf[mid]<u.x) lo = mid; else hi = mid;
    }
    float r = (lo+(u.x-cdf[lo])/(cdf[hi]-cdf[lo])) * (radius/count);
    float z = 2*u.y-1, phi = 2*M_PI_F*u.z;
    // Local density (bohr^-3) = spherical average times the angular density
    // relative to isotropic. Carried in w to colour each large dot.
    float density=mix(rho[lo],rho[hi],(u.x-cdf[lo])/(cdf[hi]-cdf[lo]));
    if (orbital==1) {
        z = copysign(pow(abs(z),1.0f/3),z);
        density *= 3*z*z;
    }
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
        density*=(upper-lower)*256;
    } else if (orbital>=2) {
        uint left=0,right=intervals;
        while (right-left>1) {
            uint mid=(left+right)/2;
            if (angles[mid]<abs(z)) left=mid; else right=mid;
        }
        float fraction=(abs(z)-angles[left])/(angles[right]-angles[left]);
        z=copysign((left+fraction)/intervals,z);
        density*=(angles[right]-angles[left])*intervals;
    }
    float2 transverse = sqrt(1-z*z) * float2(cos(phi),sin(phi));
    dots[id] = float4(r*float3(transverse.x,z,transverse.y),density);
}

// The probability rank and direction of each particle stay fixed. Only
// the inverse radial CDF changes between frames, so no framewise resampling.
kernel void radialFlow(device const float* radii [[buffer(0)]], device float4* dots [[buffer(1)]],
                       constant uint& count [[buffer(2)]], device const float* rho [[buffer(3)]],
                       uint id [[thread_position_in_grid]]) {
    float3 u=uniform3(id);
    float index=u.x*count;
    uint i=min(uint(index),count-1);
    float r=mix(radii[i],radii[i+1],index-i);
    float z=2*u.y-1, phi=2*M_PI_F*u.z;
    float2 xy=sqrt(1-z*z)*float2(cos(phi),sin(phi));
    dots[id]=float4(r*float3(xy.x,z,xy.y),mix(rho[i],rho[i+1],index-i));
}

// Camera space: x right, y down, z away from the viewer (all bohr).
float3 view(float3 q, constant Params& p) {
    // Turn about the atom's own axis (y), then tilt.
    q.xz = float2(q.x*p.yawC+q.z*p.yawS,q.z*p.yawC-q.x*p.yawS);
    return float3(q.x,q.y*p.c-q.z*p.s,q.y*p.s+q.z*p.c);
}
// The cutaway removes everything in front of a plane through the nucleus, facing the viewer.
// The wedge and shell belong to the atom (q), so they turn with it. The wedge is
// centred on -z, facing the viewer at zero yaw; upper limits it to y<0 (screen up).
bool hidden(float3 q, float3 v, constant Params& p) {
    if (p.shell>0 && length(q)>p.shell) return true;
    if (p.wedge>0 && (!p.upper || q.y<0) && abs(atan2(q.x,-q.z))<0.5f*p.wedge) return true;
    return (p.halfDepth>0 && abs(v.z)>p.halfDepth) ||
           (p.cutaway && v.z<0);
}

// Fixed-point bilinear splats: the four weights always total 256.
kernel void splat(device const float4* dots [[buffer(0)]], device atomic_uint* counts [[buffer(1)]],
                  constant Params& p [[buffer(2)]], uint id [[thread_position_in_grid]]) {
    float3 v = view(dots[id].xyz,p);
    if (hidden(dots[id].xyz,v,p)) return;
    float2 pixel = v.xy*(p.w/p.span) + float2(p.w,p.h)*0.5f-0.5f;
    int2 base = int2(floor(pixel));
    uint2 f = uint2(round(fract(pixel)*16));
    for (uint y=0; y<2; ++y) for (uint x=0; x<2; ++x) {
        uint2 q = uint2(base+int2(x,y));
        uint weight = (x ? f.x : 16-f.x)*(y ? f.y : 16-f.y);
        if (q.x<p.w && q.y<p.h && weight)
            atomic_fetch_add_explicit(&counts[q.y*p.w+q.x],weight,memory_order_relaxed);
    }
}

// With 100 million opaque dots, rare samples in the faint tail would wrap the cloud in a
// solid shell. Dense solid views thin it: below a tenth of the white point a dot is kept
// with probability (10 density/peak)^1.5. Colour, not dot count, carries the density there.
bool faint(uint id, float density, constant Params& p) {
    return !p.large && uniform3(id^0x9e3779b9u).x > pow(10*density/p.peak,1.5f);
}
// Front-surface depth of a sphere of dotRadius pixels, as an ordered integer.
uint depthKey(float3 v, int x, int y, constant Params& p) {
    float front=v.z-sqrt(p.dotRadius*p.dotRadius+0.5f-x*x-y*y)*(p.span/p.w);
    return uint(clamp(front/(8*p.span)+0.5f,0.0f,0.999f)*4294967040.0f);
}

// A hard-edged disc of radius four pixels contains 49 pixel centres.
// Divide the fixed-point unit exactly among them; no falloff or halo.
kernel void largeSplat(device const float4* dots [[buffer(0)]], device atomic_uint* counts [[buffer(1)]],
                       constant Params& p [[buffer(2)]], device atomic_uint* depth [[buffer(3)]],
                       uint id [[thread_position_in_grid]]) {
    float3 v = view(dots[id].xyz,p);
    if (hidden(dots[id].xyz,v,p) || faint(id,dots[id].w,p)) return;
    int2 center = int2(floor(v.xy*(p.w/p.span) + float2(p.w,p.h)*0.5f));
    constexpr uint unit = 256*4096;
    uint ordinal=0;
    for (int y=-p.dotRadius;y<=p.dotRadius;++y) for (int x=-p.dotRadius;x<=p.dotRadius;++x) {
        if (x*x+y*y>p.dotRadius*p.dotRadius) continue;
        uint2 q = uint2(center+int2(x,y));
        // Dense solid dots only mark coverage; 100 million full units would overflow.
        uint weight = p.large ? unit/49 + uint(ordinal++ < unit%49) : 1;
        if (q.x<p.w && q.y<p.h) {
            atomic_fetch_add_explicit(&counts[q.y*p.w+q.x],weight,memory_order_relaxed);
            atomic_fetch_min_explicit(&depth[q.y*p.w+q.x],depthKey(v,x,y,p),memory_order_relaxed);
        }
    }
}

// Second pass: record which sphere owns the nearest surface at each pixel.
// The lowest id wins exact ties, so frames are reproducible.
kernel void largeOwner(device const float4* dots [[buffer(0)]], device const uint* depth [[buffer(3)]],
                       constant Params& p [[buffer(2)]], device atomic_uint* owner [[buffer(1)]],
                       uint id [[thread_position_in_grid]]) {
    float3 v = view(dots[id].xyz,p);
    if (hidden(dots[id].xyz,v,p) || faint(id,dots[id].w,p)) return;
    int2 center = int2(floor(v.xy*(p.w/p.span) + float2(p.w,p.h)*0.5f));
    for (int y=-p.dotRadius;y<=p.dotRadius;++y) for (int x=-p.dotRadius;x<=p.dotRadius;++x) {
        uint2 q = uint2(center+int2(x,y));
        if (x*x+y*y>p.dotRadius*p.dotRadius || q.x>=p.w || q.y>=p.h) continue;
        if (depth[q.y*p.w+q.x]==depthKey(v,x,y,p))
            atomic_fetch_min_explicit(&owner[q.y*p.w+q.x],id,memory_order_relaxed);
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

// Black, violet, magenta, red, orange, yellow, white.
float3 heat(float t) {
    constexpr float3 ramp[] = {{0,0,0},{0.13,0.03,0.36},{0.40,0.08,0.88},{0.86,0.16,0.93},
        {0.93,0.13,0.09},{1,0.5,0.08},{1,0.92,0.2},{1,1,1}};
    t = clamp(t,0.0f,1.0f)*7;
    uint j = min(uint(t),6u);
    return mix(ramp[j],ramp[j+1],t-j);
}

kernel void finish(device uchar4* pixels [[buffer(2)]], constant Params& p [[buffer(3)]],
                   device const uint* counts [[buffer(4)]],
                   device const float4* dots [[buffer(0)]], device const uint* owner [[buffer(1)]],
                   uint2 xy [[thread_position_in_grid]]) {
    uint index = xy.y*p.w+xy.x;
    uint weight = counts[index];
    if (!weight) {
        pixels[index] = uchar4(0,0,0,255);
        return;
    }
    float dither = uniform3(index).x - 0.5f;
    float3 rgb;
    if (p.solid) {
        // Nearest solid sphere: colour is local density over 2.5 decades below
        // p.peak, then matte Lambert light and a depth cue. No halo or blending.
        float4 dot4 = dots[owner[index]];
        float3 v = view(dot4.xyz,p);
        float2 offset = float2(xy)-floor(v.xy*(p.w/p.span) + float2(p.w,p.h)*0.5f);
        float3 normal = float3(offset,-sqrt(max(0.0f,p.dotRadius*p.dotRadius+0.5f-dot(offset,offset))))/sqrt(p.dotRadius*p.dotRadius+0.5f);
        float light = 0.35f+0.75f*max(0.0f,dot(normal,normalize(float3(-0.4f,-0.6f,-0.8f))));
        float fade = mix(1.0f,0.35f,smoothstep(0.0f,0.4f,v.z/p.span));
        float t = 1+log10(max(dot4.w,1e-30f)/p.peak)/2.5f;
        rgb = max(heat(max(t,0.22f))*light*fade,2.0f/255);
    } else {
        float pitch = p.span/p.w;
        float brightness = float(weight)/(256.0f*p.dots*pitch*pitch);
        // Fixed logarithmic false colour; display values only, not the test signal.
        rgb = heat(log(1+(p.orbital==11 ? 1000.0f : p.orbital>=4 ? 3000.0f*pow(float(p.orbital-3),3.5f) : p.orbital==3 ? 210000 : p.orbital==2 ? 95000 : p.orbital ? 23000 : 3000)*brightness)*(0.88f/6));
    }
    pixels[index] = uchar4(uchar3(clamp(255*rgb.bgr+0.5f+dither,0.0f,255.0f)),255);
}
