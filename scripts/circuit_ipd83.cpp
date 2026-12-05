// Source-supported nominal voltage equations (IPD-71), diffusive v2 coupling.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <string>
#include <iostream>
#include <stdexcept>
#include <vector>
using State = std::array<double,84>;
using Neighbors = std::array<std::vector<int>,28>;

State rhs(const State& v,const Neighbors& neighbors,double coupling) {
    State derivative{};
    constexpr double threshold=.7+(.7+9.0)*10000.0/68000.0;
    constexpr double delta=5000000.0*10000.0/(58000.0*100000.0);
    for(int i=0;i<28;i++) {
        double x=v[3*i],y=v[3*i+1],z=v[3*i+2],diff=0.;
        for(int j:neighbors[i]) diff+=v[3*j+1]-y;
        derivative[3*i]=-500.*(x+10.*y+20.*z);
        derivative[3*i+1]=-200.*(-50.*x+(1.-delta)*y-10.*coupling*diff);
        derivative[3*i+2]=10000.*(15.*std::max(0.,x-threshold)-z);
    }
    return derivative;
}
State add(const State& a,const State& b,double scale) {
    State next{};
    for(int i=0;i<84;i++) next[i]=a[i]+scale*b[i];
    return next;
}
int main(int argc,char** argv) {
    if(argc!=5) return 2;
    std::ifstream graph(argv[1]),initial(argv[2]);
    if(!graph||!initial) return 2;
    int steps=std::stoi(argv[4]);
    Neighbors neighbors;
    for(int i=0;i<28;i++) for(int j=0;j<28;j++) {
        int adjacent;
        if(!(graph>>adjacent)) return 2;
        if(adjacent) neighbors[i].push_back(j);
    }
    State v;
    for(double& value:v) if(!(initial>>value)) return 2;
    const double dt=1./(30000*steps);
    for(int index=0;index<=100;index++) {
        double coupling=index/100.;
        std::ofstream result(std::string(argv[3])+"-"+std::to_string(index)+".bin",std::ios::binary);
        if(!result) return 2;
        for(int sample=0;sample<45000;sample++) {
        for(int k=0;k<steps;k++) {
            auto a=rhs(v,neighbors,coupling);
            auto b=rhs(add(v,a,dt/2),neighbors,coupling);
            auto c=rhs(add(v,b,dt/2),neighbors,coupling);
            auto d=rhs(add(v,c,dt),neighbors,coupling);
            for(int i=0;i<84;i++) v[i]+=dt*(a[i]+2*b[i]+2*c[i]+d[i])/6;
        }
        for(double value:v) if(!std::isfinite(value)||std::abs(value)>1e6) return 3;
        if(sample>=15000) {
            for(int i=0;i<28;i++) result.write(reinterpret_cast<const char*>(&v[3*i+1]),sizeof(double));
        }
    }
        if(!result) return 4;
    }
    return 0;
}
