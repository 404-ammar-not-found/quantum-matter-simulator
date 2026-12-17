#import <AVFoundation/AVFoundation.h>
#include "render/cloud.hpp"
#include "notes.hpp"
#include <chrono>
#include <algorithm>
#include <iostream>
#include <thread>
#include <numbers>
#include <memory>

using Clock = std::chrono::steady_clock;

template<class Prepare,class Copy>
static void encode(NSURL* url,bool mp4,unsigned w,unsigned h,unsigned frames,unsigned fps,Prepare prepare,Copy copy) {
    NSError* error = nil;
    auto writer = [[AVAssetWriter alloc] initWithURL:url fileType:(mp4 ? AVFileTypeMPEG4 : AVFileTypeQuickTimeMovie) error:&error];
    if (!writer) throw std::runtime_error(error.localizedDescription.UTF8String);
    NSMutableDictionary* settings = [@{AVVideoCodecKey:(mp4 ? AVVideoCodecTypeH264 : AVVideoCodecTypeAppleProRes4444),
        AVVideoWidthKey:@(w), AVVideoHeightKey:@(h)} mutableCopy];
    // Single-pixel grain turns blocky at the default rate. 40 Mbit/s for 1080p30.
    if (mp4) settings[AVVideoCompressionPropertiesKey] = @{AVVideoAverageBitRateKey:@(0.64*w*h*fps)};
    auto input = [AVAssetWriterInput assetWriterInputWithMediaType:AVMediaTypeVideo outputSettings:settings];
    auto adaptor = [AVAssetWriterInputPixelBufferAdaptor assetWriterInputPixelBufferAdaptorWithAssetWriterInput:input
        sourcePixelBufferAttributes:@{(id)kCVPixelBufferPixelFormatTypeKey:@(kCVPixelFormatType_32BGRA),
        (id)kCVPixelBufferWidthKey:@(w), (id)kCVPixelBufferHeightKey:@(h)}];
    [writer addInput:input];
    if (![writer startWriting]) throw std::runtime_error(writer.error.localizedDescription.UTF8String);
    [writer startSessionAtSourceTime:kCMTimeZero];
    auto begin = Clock::now();
    for (unsigned i=0; i<frames; ++i) { @autoreleasepool {
        prepare(i);
        auto deadline = Clock::now() + std::chrono::seconds(30);
        while (!input.readyForMoreMediaData) {
            if (writer.status != AVAssetWriterStatusWriting || Clock::now() > deadline)
                throw std::runtime_error("Video encoder stalled");
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        CVPixelBufferRef frame = nullptr;
        if (CVPixelBufferPoolCreatePixelBuffer(nullptr,adaptor.pixelBufferPool,&frame) != kCVReturnSuccess)
            throw std::runtime_error("Cannot allocate video frame");
        if (CVPixelBufferLockBaseAddress(frame,0) != kCVReturnSuccess) {
            CVPixelBufferRelease(frame);
            throw std::runtime_error("Cannot map video frame");
        }
        auto base = static_cast<unsigned char*>(CVPixelBufferGetBaseAddress(frame));
        copy(base,CVPixelBufferGetBytesPerRow(frame));
        CVPixelBufferUnlockBaseAddress(frame,0);
        bool ok = [adaptor appendPixelBuffer:frame withPresentationTime:CMTimeMake(i,fps)];
        CVPixelBufferRelease(frame);
        if (!ok) throw std::runtime_error("Video frame rejected");
    }}
    [writer endSessionAtSourceTime:CMTimeMake(frames,fps)];
    [input markAsFinished];
    auto done = dispatch_semaphore_create(0);
    [writer finishWritingWithCompletionHandler:^{ dispatch_semaphore_signal(done); }];
    dispatch_semaphore_wait(done,DISPATCH_TIME_FOREVER);
    if (writer.status != AVAssetWriterStatusCompleted) throw std::runtime_error("Video export failed");
    double elapsed = std::chrono::duration<double>(Clock::now()-begin).count();
    std::cout << frames << " frames in " << elapsed << " s (" << elapsed/frames << " s/frame)\n";
}
#include "water_movie.hpp"

static void movie(const Scene& scene, NSURL* url, bool mp4) {
    NSDictionary* result = readJSON(scene.cache);
    if (scene.water) return waterMovie(scene,result,url,mp4);
    NSArray* samples = scene.comparison ? result[@"left"][@"density_scaled"] : result[@"density_bohr_minus3"];
    if (![scene.version isEqual:result[@"version"]] || number(result,@"intervals",1048576) != scene.intervals ||
        (!scene.tritium && (![samples isKindOfClass:NSArray.class] || samples.count!=scene.intervals+1)))
        throw std::runtime_error("Invalid cache; run solve again");
    std::vector<double> density;
    density.reserve(samples.count);
    for (id sample in samples) {
        if (![sample isKindOfClass:NSNumber.class] || !([sample doubleValue] >= 0 && std::isfinite([sample doubleValue])))
            throw std::runtime_error("Invalid density");
        density.push_back([sample doubleValue]);
    }
    auto d = scene.data;
    unsigned w = number(d,@"width",8192), h = number(d,@"height",8192);
    unsigned frames = number(d,@"frames",100000), fps = number(d,@"fps",240);
    double start = number(d,@"start_width_bohr",512), end = number(d,@"end_width_bohr",512);
    unsigned dots = number(d,@"dots",200000000);
    double turn = d[@"turn_degrees"] ? number(d,@"turn_degrees",360)*std::numbers::pi/180 : 0;
    double depth = d[@"slice_thickness_bohr"] ? number(d,@"slice_thickness_bohr",64)*0.5 : 0;
    auto radians = [&](NSString* key,unsigned max) { return d[key] ? number(d,key,max)*std::numbers::pi/180 : 0.0; };
    double tilt=radians(@"tilt_degrees",90), orbit=radians(@"orbit_degrees",3600);
    Peel peel{0,radians(@"cut_degrees",360),0,true};
    bool large = [@"large" isEqual:d[@"dot_style"]];
    if (d[@"dot_style"] && (!large || !dots || dots>1000000))
        throw std::runtime_error("Use dot_style large with 1 to 1000000 dots");
    std::vector<double> angular;
    if (scene.angularMode>=2) {
        NSArray* cdf=result[@"polar_cdf"];
        if (![cdf isKindOfClass:NSArray.class] || cdf.count!=(scene.helium ? (scene.intervals+1)*257 : 16385)) throw std::runtime_error("Missing angular CDF");
        angular.reserve(cdf.count);
        for (id value in cdf) {
            if (![value isKindOfClass:NSNumber.class]) throw std::runtime_error("Invalid angular CDF");
            angular.push_back([value doubleValue]);
        }
    }
    unsigned panel=scene.comparison ? w/2 : w;
    if (scene.comparison && w%2) throw std::runtime_error("Comparison needs an even width");
    NSArray* rows=result[@"quantiles"];
    if (scene.tritium) {
        if (![rows isKindOfClass:NSArray.class] || rows.count!=frames) throw std::runtime_error("Missing quantiles");
        density={1,1}; // Positions overwritten by radial flow before the first exposure.
    }
    Cloud cloud(density, scene.tritium ? 1 : number(result,scene.comparison ? @"radius_scaled" : @"radius_bohr",320), panel,h,dots,scene.angularMode,large,angular);
    std::unique_ptr<Cloud> right;
    if (scene.comparison) {
        NSArray* other=result[@"right"][@"density_scaled"];
        if (other.count!=samples.count) throw std::runtime_error("Invalid comparison cache");
        density.clear();
        for (NSNumber* v in other) density.push_back(v.doubleValue);
        right=std::make_unique<Cloud>(density,16,panel,h,dots,0,large);
        right->setWhitePoint(cloud.whitePoint()); // One colour scale for both panels.
    }
    auto radiiAt=[&](unsigned i) {
        NSArray* row=rows[i];
        if (row.count!=scene.intervals+1) throw std::runtime_error("Invalid quantile row");
        std::vector<float> radii;
        radii.reserve(row.count);
        for (NSNumber* r in row) radii.push_back(r.floatValue);
        return radii;
    };
    if (scene.tritium) {
        // Scale colour once, from the opening frame, so contraction reads as brightening.
        auto rho=quantileDensity(radiiAt(0));
        auto nth=rho.begin()+size_t(0.98*(rho.size()-1));
        std::nth_element(rho.begin(),nth,rho.end());
        cloud.setWhitePoint(*nth);
    }
    // Helium's small vertical shift must not be confused with a one-sided cut.
    bool cutaway=scene.helium;
    encode(url,mp4,w,h,frames,fps,[&](unsigned i) {
        auto progress = [frames](double frame) {
            double t = std::clamp(frame/std::max(1u,frames-1),0.0,1.0);
            return t*t*(3-2*t);
        };
        double t = progress(i);
        if (scene.tritium) cloud.setRadii(radiiAt(i));
        peel.yaw=orbit*i/frames; // Constant speed; a full turn loops without a repeated frame.
        cloud.draw(std::lerp(start,end,t),0,tilt+turn*t,depth,cutaway,peel);
        if (right) right->draw(std::lerp(start,end,t),0,tilt+turn*t,depth,cutaway,peel);
    },[&](unsigned char* base,size_t stride) {
        auto src = static_cast<const unsigned char*>(cloud.bgra());
        size_t rowBytes = w*4;
        if (right) {
            auto other=static_cast<const unsigned char*>(right->bgra());
            for (unsigned y=0;y<h;++y) {
                memcpy(base+y*stride,src+y*panel*4,panel*4);
                memcpy(base+y*stride+panel*4,other+y*panel*4,panel*4);
            }
        } else if (stride==rowBytes) memcpy(base,src,rowBytes*h);
        else for (unsigned y=0; y<h; ++y) memcpy(base+y*stride,src+y*rowBytes,rowBytes);
    });
}

int main(int argc, char** argv) { @autoreleasepool {
    try {
        if (argc < 2 || argc > 3) throw std::runtime_error("usage: render scene.json [output.mp4|output.mov|--notes-only]");
        Scene scene(argv[1]);
        NSString* path = nil;
        bool notesOnly = argc==3 && std::string(argv[2])=="--notes-only";
        if (argc == 3 && !notesOnly) {
            path = @(argv[2]);
        } else {
            NSString* shot = scene.data[@"shot"];
            if (![shot isKindOfClass:NSString.class] || ![[NSPredicate predicateWithFormat:
                @"SELF MATCHES %@", @"[a-z0-9]+(-[a-z0-9]+)*"] evaluateWithObject:shot])
                throw std::runtime_error("Set a lowercase shot name such as 1s-push-in");
            path = [NSString stringWithFormat:@"output/%@/%@.mp4", scene.comparison ? @"uranium" : scene.tritium ? @"tritium" : scene.helium ? @"helium" : scene.water ? @"water" : @"hydrogen", shot];
        }
        NSURL* url = [NSURL fileURLWithPath:path];
        if (notesOnly) {
            if (![NSFileManager.defaultManager fileExistsAtPath:path]) throw std::runtime_error("Movie not found");
            if(scene.water) waterNotes(scene,url); else writeNotes(scene,url);
            return 0;
        }
        bool mp4 = [url.pathExtension isEqual:@"mp4"];
        if (!mp4 && ![url.pathExtension isEqual:@"mov"])
            throw std::runtime_error("Use .mp4 for playback or .mov for ProRes");
        if (![NSFileManager.defaultManager createDirectoryAtURL:url.URLByDeletingLastPathComponent
                withIntermediateDirectories:YES attributes:nil error:nil])
            throw std::runtime_error("Cannot create output directory");
        NSString* tempName = [NSUUID.UUID.UUIDString stringByAppendingPathExtension:url.pathExtension];
        NSURL* temp = [url.URLByDeletingLastPathComponent URLByAppendingPathComponent:tempName];
        try {
            movie(scene,temp,mp4);
            if (rename(temp.fileSystemRepresentation,url.fileSystemRepresentation) != 0)
                throw std::runtime_error("Cannot replace output movie");
            if(scene.water) waterNotes(scene,url); else writeNotes(scene,url);
            std::cout << path.UTF8String << '\n';
        } catch (...) {
            [NSFileManager.defaultManager removeItemAtURL:temp error:nil];
            throw;
        }
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}}
