#pragma once
#include <vector>
#include <cstdint>
#include <sstream>
#include <iomanip>

struct WaterView {
    struct Atom {double x,y,z; bool oxygen;};
    std::vector<Atom> atoms;
    double span=0,ref,pred;
    unsigned index;
    WaterView(NSDictionary* shot,unsigned order) {
        NSArray* xyz=shot[@"xyz"];
        if(xyz.count!=3*order || !shot[@"ref"] || !shot[@"pred"]) throw std::runtime_error("Invalid water sample");
        ref=[shot[@"ref"] doubleValue]; pred=[shot[@"pred"] doubleValue]; index=[shot[@"index"] unsignedIntValue];
        double x=0,y=0,z=0;
        for(NSArray* p in xyz) {
            if(p.count!=3) throw std::runtime_error("Invalid water site");
            Atom a{[p[0] doubleValue],[p[1] doubleValue],[p[2] doubleValue],atoms.size()%3==0};
            atoms.push_back(a); x+=a.x; y+=a.y; z+=a.z;
        }
        for(auto& a:atoms) {
            a.x-=x/atoms.size(); a.y-=y/atoms.size(); a.z-=z/atoms.size();
            span=std::max(span,2.4*(std::hypot(a.x,a.y,a.z)+0.55));
        }
    }
    // One hard-edged shaded sphere per nucleus, not a wavefunction or a fitted atomic radius.
    void draw(unsigned char* base,size_t stride,int width,int height,double angle) const {
        auto sites=atoms;
        for(auto& a:sites) {
            double x=a.x*std::cos(angle)+a.z*std::sin(angle);
            double z=a.z*std::cos(angle)-a.x*std::sin(angle);
            a.x=x; a.z=z*std::cos(0.42)-a.y*std::sin(0.42);
            a.y=a.y*std::cos(0.42)+z*std::sin(0.42);
        }
        std::sort(sites.begin(),sites.end(),[](auto& a,auto& b){return a.z<b.z;});
        for(int y=0;y<height;++y) std::fill_n(reinterpret_cast<uint32_t*>(base+y*stride),width,0xff000000u);
        double scale=std::min(width/2,height)/span;
        for(int side=0;side<2;++side) {
            double energy=side ? pred : ref;
            double strength=0.23+0.77*std::tanh(std::asinh(std::abs(energy))/2);
            auto tint=[&](int target){return uint32_t(std::round(192+(target-192)*strength));};
            uint32_t color=0xff000000u | tint(energy<0 ? 8 : 255)<<16 | tint(energy<0 ? 156 : 66)<<8 | tint(energy<0 ? 255 : 10);
            for(auto a:sites) {
                int cx=std::lround((1+2*side)*width/4.+a.x*scale),cy=std::lround(height/2.-a.y*scale);
                int radius=std::max(1,int(std::round(scale*(a.oxygen ? 0.55 : 0.31))));
                for(int y=-radius;y<=radius;++y) {
                    if(cy+y<0 || cy+y>=height) continue;
                    int dx=int(std::sqrt(radius*radius-y*y));
                    auto row=reinterpret_cast<uint32_t*>(base+(cy+y)*stride);
                    for(int x=std::max(-dx,-cx);x<=dx && cx+x<width;++x) {
                        // Same matte light as the electron dots; hue still encodes the energy.
                        double nz=std::sqrt(std::max(0.,double(radius*radius-x*x-y*y)));
                        double light=std::min(1.,0.35+0.75*std::max(0.,(-0.4*x-0.6*y+0.8*nz)/(radius*std::sqrt(1.16))));
                        uint32_t c=a.oxygen ? color : 0xfff6faffu, out=0xff000000u;
                        for(int shift:{0,8,16}) out|=uint32_t(std::lround((c>>shift&255)*light))<<shift;
                        row[cx+x]=out;
                    }
                }
            }
        }
    }
};
static std::vector<WaterView> waterViews(const Scene& scene,NSDictionary* result) {
    NSArray* shots=result[@"shots"];
    if(![scene.version isEqual:result[@"version"]] || shots.count!=4)
        throw std::runtime_error("Run build/train_water --export-validation");
    std::vector<WaterView> views;
    for(NSDictionary* shot in shots) views.emplace_back(shot,scene.water);
    return views;
}
static void waterMovie(const Scene& scene,NSDictionary* result,NSURL* url,bool mp4) {
    auto views=waterViews(scene,result);
    auto d=scene.data;
    unsigned w=number(d,@"width",8192),h=number(d,@"height",8192),frames=number(d,@"frames",100000),fps=number(d,@"fps",240);
    if(frames%4 || frames<8 || w<128 || h<128) throw std::invalid_argument("Invalid water movie dimensions or frame count");
    unsigned frame=0,per=frames/4;
    encode(url,mp4,w,h,frames,fps,[&](unsigned i){frame=i;},[&](unsigned char* base,size_t stride){
        views.at(frame/per).draw(base,stride,w,h,0.4+std::numbers::pi*(frame%per)/(per-1));
    });
}
static void waterNotes(const Scene& scene,NSURL* url) {
    auto result=readJSON(scene.cache);
    auto views=waterViews(scene,result);
    std::ostringstream out;
    out<<"# Water "<<(scene.water==2 ? "dimers" : "trimers")<<" — reference vs neural network\n\n"
       <<"[Watch the comparison]("<<url.lastPathComponent.UTF8String<<")\n\n"
       <<(scene.water==2
          ? "Each view shows two water molecules. How much does bringing them together change their energy? The zero of energy is what you would get if you moved the molecules far apart without changing the shape of either one. A negative value means the pair has a lower energy together. A positive value means it costs energy to put them in that arrangement.\n\n"
          : "Each view shows three water molecules. You could estimate their interaction energy by adding up the contributions from the three possible pairs. But the presence of a third molecule can change how the other two interact. The colour shows the extra contribution that the pair calculation misses. A negative value lowers the energy relative to that estimate; a positive value raises it.\n\n")
       <<"The left panel shows the published energy and the right shows the neural network’s prediction for the same arrangement. The small white dots are hydrogen nuclei. The larger dots are oxygen nuclei, coloured blue for a negative contribution and orange for a positive one. Stronger colour means a larger magnitude on the same non-linear scale. The colour describes the whole group. Dot sizes are for visibility.\n\n"
       <<"Watch the third view, starting at "<<[scene.data[@"frames"] doubleValue]/(2*[scene.data[@"fps"] doubleValue])<<" seconds. "
       <<(views[2].ref*views[2].pred<0 ? "The colours switch between blue and orange across the panels. The network gets the sign wrong here." : "Compare the colours to see how closely the network matches the reference.")
       <<" Each camera turn covers 180°. Each cut brings up a different arrangement from the validation set. The molecules are not moving from one arrangement to the next.\n\n"
       <<"## Reading the results\n\nWe ranked the examples by the size of the prediction error, ignoring its sign. The first example has a smaller error than about 90% of the set. The last is near the worst 1%. Energy is in millihartree (mHa), a thousandth of a hartree. One bohr is about 0.0529 nm.\n\n"
       <<"| Start (s) | Absolute error percentile | Dataset row (0-based) | Width per side (bohr) | Reference (mHa) | Model (mHa) |\n|---:|---:|---:|---:|---:|---:|\n";
    int i=0;
    for(int q:{10,50,90,99}) {
        auto& v=views[i];
        out<<std::defaultfloat<<"| "<<i*[scene.data[@"frames"] doubleValue]/(4*[scene.data[@"fps"] doubleValue])<<" | "<<q<<" | "<<v.index<<" | "<<std::fixed<<std::setprecision(2)<<v.span<<" | "<<std::setprecision(5)<<v.ref<<" | "<<v.pred<<" |\n";
        ++i;
    }
    out<<"\nWe tested the saved MLX model in double precision on arrangements kept out of training. The root-mean-square error, which gives more weight to larger mistakes, was "<<[result[@"rmse"] doubleValue]<<" mHa across "<<[result[@"count"] intValue]<<" validation clusters (every tenth row). This tests the predicted energies. It does not tell us how accurately the model predicts forces or how molecules move in liquid water.\n\nSource: [Zhu & Paesani, 2025](https://doi.org/10.1021/acs.jctc.5c00407), MB-pol(PIFS) training geometries, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).\n";
    if(![@(out.str().c_str()) writeToURL:[url.URLByDeletingPathExtension URLByAppendingPathExtension:@"md"] atomically:YES encoding:NSUTF8StringEncoding error:nil]) throw std::runtime_error("Water notes failed");
}
