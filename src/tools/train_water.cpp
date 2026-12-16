#include "data/reference.hpp"
#include <mlx/mlx.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <random>
#include <unordered_map>

namespace mx=mlx::core;
using Params=std::vector<mx::array>;
using Vec=std::array<double,3>;
using Rows=std::vector<double>;
constexpr int hidden=64;

// Scalar and vector messages, contracted to rotational invariants (cf.
// Schütt et al., PaiNN, ICML 2021). All distances in bohr. Sum over
// equivalent sites; do not use the position of a water in the input list.
Rows features(const reference::Water& sample) {
    auto& r=sample.positions;
    Rows out;
    double electrostatic=0;
    for(int i=0;i<r.size();++i) {
        double scalar[2][6]={};
        Vec vector[2][6]={};
        for(int j=0;j<r.size();++j) if(i!=j) {
            Vec delta;
            for(int k=0;k<3;++k) delta[k]=r[j][k]-r[i][k];
            double d=std::hypot(delta[0],delta[1],delta[2]);
            if(!(d>0)) throw std::runtime_error("Coincident sites");
            int type=j%3!=0;
            // Neutral Coulomb descriptor, not a prescribed physical charge.
            if(i<j && i/3!=j/3) electrostatic+=(i%3 ? 1. : -2.)*(type ? 1. : -2.)/d;
            for(int b=0;b<6;++b) {
                double w=std::exp(-d*(b+1)/6.0);
                scalar[type][b]+=w;
                for(int k=0;k<3;++k) vector[type][b][k]+=w*delta[k]/d;
            }
        }
        out.push_back(i%3==0);
        for(int b=0;b<6;++b) {
            for(int a=0;a<2;++a) {
                out.push_back(scalar[a][b]);
                for(int c=a;c<2;++c)
                    out.push_back(std::inner_product(vector[a][b].begin(),vector[a][b].end(),vector[c][b].begin(),0.));
            }
        }
        out.push_back(0); // filled after all pair contributions
    }
    for(int i=0;i<r.size();++i) out[i*32+31]=electrostatic;
    return out;
}

// Short-range cluster regression experiment, NOT a periodic water potential.
// Predict n-body energy in millihartree. MLX GPU tensors use float32.
mx::array predict(const Params& p,const mx::array& x) {
    auto h=mx::matmul(x,p[0])+p[1];
    h=h*mx::sigmoid(h);
    h=mx::matmul(h,p[2])+p[3];
    h=h*mx::sigmoid(h);
    return mx::matmul(mx::mean(h,1),p[4])+p[5];
}
// Reevaluate learned GPU weights with double accumulators and activations.
// Use the same normalization fitted on training examples only.
double cpuEnergy(const Params& p,const double* row,int sites) {
    double energy=p[5].data<float>()[0];
    for(int s=0;s<sites;++s) {
        double a[hidden],b[hidden];
        auto layer=[&](const double* in,int width,int index,double* out) {
            for(int j=0;j<hidden;++j) {
                double h=p[index+1].data<float>()[j];
                for(int k=0;k<width;++k) h+=in[k]*p[index].data<float>()[k*hidden+j];
                out[j]=h/(1+std::exp(-h));
            }
        };
        layer(row+32*s,32,0,a);
        layer(a,hidden,2,b);
        for(int k=0;k<hidden;++k) energy+=b[k]*p[4].data<float>()[k]/sites;
    }
    return energy;
}
void train(int n,int epochs) {
    auto samples=reference::water("datasets/raw/"+std::to_string(n)+"b_data.xyz",n);
    int count=samples.size(),sites=3*n;
    Rows x,y;
    x.reserve(count*sites*32);
    std::vector<int> train,test;
    std::mt19937 rng(42);
    for(int i=0;i<count;++i) {
        auto row=features(samples[i]);
        x.insert(x.end(),row.begin(),row.end());
        y.push_back(1000*samples[i].manyBody);
        (i%10==0 ? test : train).push_back(i);
    }
    Rows mu(32),sd(32);
    for(int i:train) for(int k=0;k<sites*32;++k) mu[k%32]+=x[i*sites*32+k];
    for(auto& a:mu) a/=train.size()*sites;
    for(int i:train) for(int k=0;k<sites*32;++k) {
        double v=x[i*sites*32+k]-mu[k%32]; sd[k%32]+=v*v;
    }
    for(auto& a:sd) a=std::sqrt(a/(train.size()*sites));
    for(size_t k=0;k<x.size();++k) x[k]=(x[k]-mu[k%32])/sd[k%32];
    mx::array X(x.begin(),{count,sites,32},mx::float32),Y(y.begin(),{count,1},mx::float32);
    mx::random::seed(42);
    Params p,m,v;
    for(int width:{32,hidden,hidden}) {
        int next=p.size()==4 ? 1 : hidden;
        p.push_back(mx::random::normal({width,next})*std::sqrt(2./width));
        p.push_back(mx::zeros({next}));
    }
    for(auto& w:p) {m.push_back(mx::zeros_like(w));v.push_back(mx::zeros_like(w));}
    int step=0;
    auto valid=mx::array(test.begin(),{int(test.size())});
    auto vx=mx::take(X,valid,0),vy=mx::take(Y,valid,0);
    double baseline=mx::sqrt(mx::mean(mx::square(vy))).item<float>();
    double rmse=0;
    for(int epoch=1;epoch<=epochs;++epoch) {
        std::shuffle(train.begin(),train.end(),rng);
        for(int start=0;start<train.size();start+=512) {
            int size=std::min(512,int(train.size())-start);
            auto ids=mx::array(train.begin()+start,{size});
            auto bx=mx::take(X,ids,0),by=mx::take(Y,ids,0);
            auto loss=[&](const Params& w){return mx::mean(mx::square(predict(w,bx)-by));};
            auto [value,g]=mx::value_and_grad(loss,{0,1,2,3,4,5})(p);
            // Adam, Kingma & Ba (2015).
            ++step;
            double lr=0.002*std::sqrt(1-std::pow(0.999,step))/(1-std::pow(0.9,step));
            for(int k=0;k<p.size();++k) {
                m[k]=0.9*m[k]+0.1*g[k]; v[k]=0.999*v[k]+0.001*mx::square(g[k]);
                p[k]=p[k]-lr*m[k]/(mx::sqrt(v[k])+1e-8);
            }
            mx::eval(p);
        }
        rmse=mx::sqrt(mx::mean(mx::square(predict(p,vx)-vy))).item<float>();
        if(!std::isfinite(rmse)) throw std::runtime_error("Nonfinite validation error");
        std::cout<<n<<"B epoch "<<epoch<<" held-out RMSE "<<rmse<<" mHa vs zero "<<baseline<<std::endl;
    }
    auto gpu=predict(p,vx);
    mx::eval(gpu);
    double maxDelta=0;
    for(int i=0;i<64;++i) {
        double cpu=cpuEnergy(p,x.data()+test[i]*sites*32,sites);
        if(!std::isfinite(cpu)) throw std::runtime_error("Nonfinite CPU prediction");
        maxDelta=std::max(maxDelta,std::abs(cpu-gpu.data<float>()[i]));
    }
    std::cout<<"64 CPU/GPU predictions, max difference "<<maxDelta<<" mHa\n";
    if(maxDelta>0.001 || rmse>=baseline) throw std::runtime_error("Cluster regression check failed");
    std::unordered_map<std::string,mx::array> weights;
    for(int k=0;k<p.size();++k) weights.emplace("parameter"+std::to_string(k),p[k]);
    weights.emplace("mean",mx::array(mu.begin(),{32},mx::float32));
    weights.emplace("scale",mx::array(sd.begin(),{32},mx::float32));
    mx::save_safetensors("build/water-"+std::to_string(n)+"b.safetensors",weights,
        {{"version","cluster-vector-v1"},{"source","Paesani MB-pol(PIFS) 8da5387394b372a4f46bb4de67c7a6068f4483f8"},
         {"settings","Adam lr=.002 batch=512 seed=42 holdout=index%10==0, 32-64-64-1 SiLU, bohr/mHa"},
         {"order",std::to_string(n)},{"epochs",std::to_string(epochs)},{"holdout_rmse_mHa",std::to_string(rmse)}});
}
// Evaluate saved weights, not a refit. Store real validation geometries and
// paired n-body energies independently of camera and presentation settings.
void exportValidation(int n) {
    auto [weights,meta]=mx::load_safetensors("build/water-"+std::to_string(n)+"b.safetensors");
    if(meta.at("version")!="cluster-vector-v1" || std::stoi(meta.at("order"))!=n)
        throw std::runtime_error("Wrong water checkpoint");
    Params p;
    for(int i=0;i<6;++i) p.push_back(weights.at("parameter"+std::to_string(i)));
    auto mu=weights.at("mean"),sd=weights.at("scale");
    mx::eval(p); mx::eval(mu,sd);
    int sizes[]={32*64,64,64*64,64,64,1};
    for(int i=0;i<6;++i) if(p[i].size()!=sizes[i] || p[i].dtype()!=mx::float32)
        throw std::runtime_error("Wrong network shape");
    if(mu.size()!=32 || sd.size()!=32 || mu.dtype()!=mx::float32 || sd.dtype()!=mx::float32)
        throw std::runtime_error("Wrong normalization shape");
    auto data=reference::water("datasets/raw/"+std::to_string(n)+"b_data.xyz",n);
    std::vector<std::pair<double,size_t>> errors;
    Rows predictions;
    double sum=0;
    for(size_t i=0;i<data.size();i+=10) {
        auto x=features(data[i]);
        for(size_t j=0;j<x.size();++j) x[j]=(x[j]-mu.data<float>()[j%32])/sd.data<float>()[j%32];
        double y=cpuEnergy(p,x.data(),3*n),delta=y-1000*data[i].manyBody;
        if(!std::isfinite(delta)) throw std::runtime_error("Invalid prediction");
        errors.emplace_back(std::abs(delta),i);
        predictions.push_back(y);
        sum+=delta*delta;
    }
    std::sort(errors.begin(),errors.end());
    double rmse=std::sqrt(sum/errors.size());
    if(std::abs(rmse-std::stod(meta.at("holdout_rmse_mHa")))>1e-5)
        throw std::runtime_error("Checkpoint validation mismatch");
    std::filesystem::create_directories("cache");
    std::ofstream out("cache/water-"+std::to_string(n)+"b.json");
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<std::setprecision(16)<<R"({"version":"cluster-vector-v1","method":"CPU saved weights, index%10==0, absolute error percentiles","count":)"<<errors.size()<<R"(,"rmse":)"<<rmse<<R"(,"shots":[)";
    for(int percentile:{10,50,90,99}) {
        size_t i=errors[(errors.size()-1)*percentile/100].second;
        if(percentile!=10) out<<',';
        out<<R"({"index":)"<<i<<R"(,"ref":)"<<1000*data[i].manyBody<<R"(,"pred":)"<<predictions[i/10]<<R"(,"xyz":[)";
        for(int j=0;j<3*n;++j) {
            auto r=data[i].positions[j];
            if(j) out<<',';
            out<<'['<<r[0]<<','<<r[1]<<','<<r[2]<<']';
        }
        out<<"]}";
    }
    out<<"]}\n";
    std::cout<<n<<"B: "<<errors.size()<<" saved-model predictions, RMSE "<<rmse<<" mHa\n";
}
int main(int argc,char** argv) try {
    if(argc==2 && std::string(argv[1])=="--export-validation") {
        for(int n:{2,3}) exportValidation(n);
        return 0;
    }
    if(argc!=1) throw std::invalid_argument("usage: train_water [--export-validation]");
    for(int n:{2,3}) train(n,20);
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
