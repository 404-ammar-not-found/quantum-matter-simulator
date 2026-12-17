// Live window onto one electron cloud. Drag to orbit, scroll or pinch to zoom.
#import <AppKit/AppKit.h>
#import <QuartzCore/QuartzCore.h>
#include "render/cloud.hpp"
#include "hydrogen/orbital.hpp"
#include "scene.hpp"
#include <algorithm>
#include <iostream>
#include <memory>
#include <numbers>

static constexpr unsigned W=1920, H=1080, dots=250000;
static constexpr double kPi=std::numbers::pi;

@interface Viewer : NSView <NSApplicationDelegate>
- (instancetype)initWithScene:(const char*)path;
- (NSView*)controls;
@end

@implementation Viewer {
    std::unique_ptr<Cloud> cloud;
    Peel peel;
    double pitch, span, fit, extent; // radians, bohr, bohr, bohr
    bool dirty, symmetricCut;
    NSPopUpButton *n, *l, *m;
    NSSlider *wedge, *shell;
    NSButton *lower, *spin;
    NSTextField* readout;
    NSTimer* timer;
}

- (instancetype)initWithScene:(const char*)path {
    self=[super initWithFrame:NSMakeRect(0,0,1280,720)];
    self.wantsLayer=YES;
    self.layer.backgroundColor=NSColor.blackColor.CGColor;
    self.layer.contentsGravity=kCAGravityResizeAspect;
    auto popup=[&](SEL action) {
        auto p=[[NSPopUpButton alloc] initWithFrame:NSZeroRect pullsDown:NO];
        p.target=self; p.action=action;
        return p;
    };
    n=popup(@selector(chooseState:)); l=popup(@selector(chooseState:)); m=popup(@selector(chooseState:));
    for (int i=1;i<=7;++i) [n addItemWithTitle:[NSString stringWithFormat:@"n = %d",i]];
    wedge=[NSSlider sliderWithValue:180 minValue:0 maxValue:360 target:self action:@selector(adjust:)];
    shell=[NSSlider sliderWithValue:1 minValue:0.02 maxValue:1 target:self action:@selector(adjust:)];
    lower=[NSButton checkboxWithTitle:@"Cut lower half too" target:self action:@selector(adjust:)];
    spin=[NSButton checkboxWithTitle:@"Spin" target:self action:@selector(adjust:)];
    readout=[NSTextField labelWithString:@""];
    readout.font=[NSFont monospacedDigitSystemFontOfSize:12 weight:NSFontWeightRegular];
    if (path) [self loadScene:path];
    else {
        [n selectItemAtIndex:3];
        [self fillMenus:3 order:1]; // 4f, m = ±1: hollow lobes above and below a ring
        [self buildState];
    }
    [self resetView:nil];
    timer=[NSTimer timerWithTimeInterval:1.0/60 target:self selector:@selector(tick) userInfo:nil repeats:YES];
    [NSRunLoop.mainRunLoop addTimer:timer forMode:NSRunLoopCommonModes]; // keep drawing while sliders track
    return self;
}

// Frame the radius that holds 99% of the probability; peel between it and the nucleus.
- (void)show:(const std::vector<double>&)rho radius:(double)radius angular:(const std::vector<double>&)angular mode:(unsigned)mode {
    std::vector<double> cdf(rho.size());
    for (size_t i=1;i<rho.size();++i) cdf[i]=cdf[i-1]+rho[i]*i*i;
    auto edge=std::lower_bound(cdf.begin(),cdf.end(),0.99*cdf.back())-cdf.begin();
    extent=radius*edge/(rho.size()-1);
    cloud=std::make_unique<Cloud>(rho,radius,W,H,dots,mode,true,angular);
    fit=span=2.1*extent*W/H;
    dirty=true;
}

- (void)fillMenus:(int)wantL order:(int)wantM {
    int top=int(n.indexOfSelectedItem);
    wantL=std::clamp(wantL,0,top);
    wantM=std::clamp(wantM,0,wantL);
    [l removeAllItems]; [m removeAllItems];
    for (int i=0;i<=top;++i) [l addItemWithTitle:[NSString stringWithFormat:@"l = %d (%c)",i,"spdfghi"[i]]];
    for (int i=0;i<=wantL;++i) [m addItemWithTitle:[NSString stringWithFormat:i ? @"m = ±%d" : @"m = %d",i]];
    [l selectItemAtIndex:wantL]; [m selectItemAtIndex:wantM];
}

- (void)buildState {
    int N=int(n.indexOfSelectedItem)+1, L=int(l.indexOfSelectedItem), M=int(m.indexOfSelectedItem);
    auto state=hydrogen::orbital(N,L,M);
    [self show:state.rho radius:state.radius angular:state.polar mode:2];
    self.window.title=[NSString stringWithFormat:@"Hydrogen %d%c, m = %d",N,"spdfghi"[L],M];
}

- (void)chooseState:(id)sender {
    double zoom=span/fit;
    [self fillMenus:int(l.indexOfSelectedItem) order:int(m.indexOfSelectedItem)];
    [self buildState];
    span=fit*zoom;
}

- (void)loadScene:(const char*)path {
    Scene scene(path);
    if (scene.water || scene.tritium || scene.comparison)
        throw std::runtime_error("preview opens hydrogen and helium scenes; use render for this one");
    auto result=readJSON(scene.cache);
    if (![scene.version isEqual:result[@"version"]]) throw std::runtime_error("Invalid cache; run solve again");
    auto read=[&](NSString* key) {
        std::vector<double> out;
        for (NSNumber* v in result[key]) out.push_back(v.doubleValue);
        return out;
    };
    auto rho=read(@"density_bohr_minus3");
    if (rho.size()!=scene.intervals+1) throw std::runtime_error("Invalid cache; run solve again");
    [self show:rho radius:number(result,@"radius_bohr",320) angular:read(@"polar_cdf") mode:scene.angularMode];
    // Helium's electron shift runs along the axis; an upper-only cut would mimic it.
    symmetricCut=scene.helium;
    for (NSPopUpButton* p in @[n,l,m]) p.hidden=YES; // The scene fixes the state.
}

- (void)adjust:(id)sender {
    peel.wedge=wedge.doubleValue*kPi/180;
    peel.shell=shell.doubleValue<1 ? shell.doubleValue*extent : 0;
    peel.upper=lower.state!=NSControlStateValueOn;
    dirty=true;
}

- (void)resetView:(id)sender {
    peel.yaw=0.45; pitch=0.4; span=fit;
    wedge.doubleValue=180; shell.doubleValue=1;
    lower.state=symmetricCut ? NSControlStateValueOn : NSControlStateValueOff;
    spin.state=NSControlStateValueOff;
    [self adjust:nil];
}

- (void)tick {
    if (spin.state==NSControlStateValueOn) { peel.yaw+=2*kPi/(12*60); dirty=true; }
    if (!dirty) return;
    dirty=false;
    if (peel.shell>0) peel.shell=shell.doubleValue*extent; // a new state changes the extent
    try { cloud->draw(span,0,pitch,0,false,peel); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; [NSApp terminate:nil]; return; }
    auto data=CFDataCreate(nullptr,static_cast<const UInt8*>(cloud->bgra()),W*H*4);
    auto provider=CGDataProviderCreateWithCFData(data);
    auto space=CGColorSpaceCreateWithName(kCGColorSpaceSRGB);
    auto image=CGImageCreate(W,H,8,32,W*4,space,CGBitmapInfo(kCGBitmapByteOrder32Little)|CGBitmapInfo(kCGImageAlphaNoneSkipFirst),provider,nullptr,false,kCGRenderingIntentDefault);
    [CATransaction begin];
    [CATransaction setDisableActions:YES];
    self.layer.contents=(__bridge id)image;
    [CATransaction commit];
    CGImageRelease(image); CGColorSpaceRelease(space); CGDataProviderRelease(provider); CFRelease(data);
    readout.stringValue=[NSString stringWithFormat:@"r < %.1f bohr",peel.shell>0 ? peel.shell : extent];
    if (peel.shell<=0) readout.stringValue=@"all layers";
}

- (void)mouseDragged:(NSEvent*)e {
    peel.yaw-=e.deltaX*0.008;
    pitch=std::clamp(pitch+e.deltaY*0.008,-kPi/2,kPi/2);
    dirty=true;
}
- (void)zoomBy:(double)factor { span=std::clamp(span*factor,fit/20,fit*4); dirty=true; }
- (void)scrollWheel:(NSEvent*)e { [self zoomBy:std::exp(-e.scrollingDeltaY*(e.hasPreciseScrollingDeltas ? 0.005 : 0.08))]; }
- (void)magnifyWithEvent:(NSEvent*)e { [self zoomBy:std::exp(-e.magnification)]; }
- (BOOL)applicationShouldTerminateAfterLastWindowClosed:(NSApplication*)app { return YES; }

- (NSView*)controls {
    auto reset=[NSButton buttonWithTitle:@"Reset" target:self action:@selector(resetView:)];
    auto row=[NSStackView stackViewWithViews:@[n,l,m,[NSTextField labelWithString:@"Cut open"],wedge,lower,
        [NSTextField labelWithString:@"Peel layers"],shell,readout,spin,reset]];
    row.edgeInsets=NSEdgeInsetsMake(8,12,8,12);
    shell.userInterfaceLayoutDirection=NSUserInterfaceLayoutDirectionRightToLeft; // drag right to peel
    [wedge.widthAnchor constraintGreaterThanOrEqualToConstant:120].active=YES;
    [shell.widthAnchor constraintGreaterThanOrEqualToConstant:120].active=YES;
    [readout.widthAnchor constraintEqualToConstant:105].active=YES;
    return row;
}
@end

int main(int argc, char** argv) { @autoreleasepool {
    try {
        if (argc>2) throw std::runtime_error("usage: preview [scene.json]");
        auto app=NSApplication.sharedApplication;
        app.activationPolicy=NSApplicationActivationPolicyRegular;
        auto menu=[[NSMenu alloc] init];
        auto item=[menu addItemWithTitle:@"" action:nil keyEquivalent:@""];
        item.submenu=[[NSMenu alloc] init];
        [item.submenu addItemWithTitle:@"Quit" action:@selector(terminate:) keyEquivalent:@"q"];
        app.mainMenu=menu;
        auto viewer=[[Viewer alloc] initWithScene:argc==2 ? argv[1] : nullptr];
        app.delegate=viewer;
        auto window=[[NSWindow alloc] initWithContentRect:NSMakeRect(0,0,1280,764)
            styleMask:NSWindowStyleMaskTitled|NSWindowStyleMaskClosable|NSWindowStyleMaskMiniaturizable|NSWindowStyleMaskResizable
            backing:NSBackingStoreBuffered defer:NO];
        window.releasedWhenClosed=NO;
        window.title=argc==2 ? @(argv[1]).lastPathComponent : @"Hydrogen 4f, m = 1";
        auto bar=[viewer controls];
        auto content=window.contentView;
        for (NSView* v in @[viewer,bar]) { v.translatesAutoresizingMaskIntoConstraints=NO; [content addSubview:v]; }
        [viewer setContentHuggingPriority:1 forOrientation:NSLayoutConstraintOrientationVertical];
        [NSLayoutConstraint activateConstraints:@[
            [viewer.topAnchor constraintEqualToAnchor:content.topAnchor],
            [viewer.leadingAnchor constraintEqualToAnchor:content.leadingAnchor],
            [viewer.trailingAnchor constraintEqualToAnchor:content.trailingAnchor],
            [viewer.bottomAnchor constraintEqualToAnchor:bar.topAnchor],
            [viewer.heightAnchor constraintGreaterThanOrEqualToConstant:360],
            [bar.leadingAnchor constraintEqualToAnchor:content.leadingAnchor],
            [bar.trailingAnchor constraintEqualToAnchor:content.trailingAnchor],
            [bar.heightAnchor constraintEqualToConstant:44],
            [bar.bottomAnchor constraintEqualToAnchor:content.bottomAnchor]]];
        [window setContentSize:NSMakeSize(1280,764)];
        [window center];
        [window makeKeyAndOrderFront:nil];
        [app activateIgnoringOtherApps:YES];
        [app run];
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}}
