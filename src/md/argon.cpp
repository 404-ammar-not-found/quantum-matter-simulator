#include "data/reference.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace reference {
// Cencek, Garberoglio, Harvey, McLinden & Szalewicz, DOI 10.1021/jp4018579.
// Adapted from Ar3.f (SI, CC BY-NC 4.0), reorganized by opposite edge.
// Only the nonadditive term, in hartree; all three distances in bohr.
double ArgonFit::energy(std::array<double,3> r) const {
    using std::cos;
    for(double x:r) if(!(x>0 && std::isfinite(x))) throw std::invalid_argument("Invalid Ar3 distance");
    std::sort(r.begin(),r.end());
    if(r[2]>r[0]+r[1]) throw std::invalid_argument("Not a triangle");
    double t[3],p[3][5];
    for(int i=0;i<3;++i) {
        double a=r[i],b=r[(i+1)%3],c=r[(i+2)%3];
        double x=std::clamp((b*b+c*c-a*a)/(2*b*c),-1.,1.);
        t[i]=std::acos(x);
        p[i][0]=1; p[i][1]=x;
        for(int l=2;l<=4;++l) p[i][l]=((2*l-1)*x*p[i][l-1]-(l-1)*p[i][l-2])/l;
    }
    double e=0;
    int n=0;
    for(int a=0;a<=4;++a) for(int b=a;b<=4;++b) for(int c=b;c<=4;++c) {
        double angular=0;
        for(int i=0;i<3;++i) {
            int j=(i+1)%3,k=(i+2)%3;
            angular+=p[i][a]*(p[j][b]*p[k][c]+p[k][b]*p[j][c]);
        }
        e+=linear[n]*std::exp(-beta[n]*(r[0]+r[1]+r[2]))*angular;
        ++n;
    }
    // Tang-Toennies damping times the inverse power. A zero exponent
    // denotes an absent edge, not order-zero damping.
    auto radial=[&](int group,int i,int power) {
        if(!power) return 1.;
        double x=r[i]*beta[35+group],term=1,sum=1;
        for(int k=1;k<=power;++k) sum+=(term*=x/k);
        return (1-std::exp(-x)*sum)/std::pow(r[i],power);
    };
    double prod=cos(t[0])*cos(t[1])*cos(t[2]);
    double triple=cos(2*t[0])*cos(2*t[1])*cos(2*t[2]);
    double diff=0;
    for(int i=0;i<3;++i) diff+=cos(2*(t[i]-t[(i+1)%3]));
    for(int i=0;i<3;++i) {
        int j=(i+1)%3,k=(i+2)%3;
        auto d=[&](int g,int a,int b,int c) {
            return radial(g,i,a)*radial(g,j,b)*radial(g,k,c);
        };
        double x=t[i],y=t[j],z=t[k],u=cos(x),v=cos(y-z);
        if(i==0) {
            e+=173.9*3*(1+3*prod)*d(0,3,3,3);
            e+=20570*0.1171875*(-27+220*prod+490*triple+175*diff)*d(4,5,5,5);
        }
        e+=851.2*0.1875*(9*u-25*cos(3*x)+6*v*(3+5*cos(2*x)))*d(1,3,4,4);
        e+=8541*0.15625*(9+8*cos(2*x)-49*cos(4*x)+6*v*(9*u+7*cos(3*x)))*d(2,3,5,5);
        e+=4177*0.234375*(3*(u+5*cos(3*x))+20*v*(1-3*cos(2*x))+70*cos(2*(y-z))*u)*d(3,5,4,4);
        e+=linear[35]*9*(1+u*u)*d(5,0,6,6);
        auto mixed=[&](double a,double b) {
            return (-144*u+36*cos(a+b)+216*cos(a-b)-120*cos(3*x)-720*cos(x-2*a)-72*cos(x-2*b))/32;
        };
        e+=linear[36]*(mixed(y,z)*d(6,3,7,4)+mixed(z,y)*d(6,3,4,7));
        e+=linear[37]*(-111*u-750*cos(3*x)+180*cos(y+z)+108*v-90*cos(x-2*y)-90*cos(x-2*z))/32*d(7,6,4,4);
        e-=linear[38]*0.5*(9*(cos(2*y)+cos(2*z))+54*cos(2*x))*d(8,8,3,3);
        e-=linear[39]*(1485*u+384*cos(3*x))/64*d(9,0,7,7);
        e+=linear[40]*0.25*(369+288*u*u)*(d(10,0,8,6)+d(10,0,6,8));
    }
    if(!std::isfinite(e)) throw std::runtime_error("Nonfinite Ar3 energy");
    return e;
}
}
