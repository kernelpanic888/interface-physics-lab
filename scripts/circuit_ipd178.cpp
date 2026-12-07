// Source-supported nominal voltage equations (IPD-71), diffusive v2 coupling.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <string>
#include <iostream>
#include <stdexcept>
#include <vector>
using Scales = std::array<double,28>;
using State = std::array<double,84>;
using Neighbors = std::array<std::vector<int>,28>;
std::array<std::vector<double>,3> tables;
std::array<int,28> table_id;
Scales rc,zrate;
double activation(double v,int node){const auto& table=tables[table_id[node]];double f=(v+12)*1000;if(f<0||f>=table.size()-1)return NAN;int i=int(f);return table[i]+(f-i)*(table[i+1]-table[i]);}

State rhs(const State& v,const Neighbors& neighbors,double coupling,const Scales& scales) {
    State derivative{};
    constexpr double threshold=.7+(.7+9.0)*10000.0/68000.0;
    
    for(int i=0;i<28;i++) {
        double x=v[3*i],y=v[3*i+1],z=v[3*i+2],diff=0.;
        double delta=5000000.0*10000.0/(rc[i]*1000.0*100000.0);
        for(int j:neighbors[i]) diff+=v[3*j+1]-y;
        derivative[3*i]=-500.*(x+10.*y+20.*z);
        derivative[3*i+1]=-200.*(-50.*x+(1.-delta)*y-10.*(neighbors[i].size()==3?coupling:coupling*3./neighbors[i].size())*diff);
        derivative[3*i+2]=10000.*zrate[i]*(activation(x,i)-z);
        for(int j=0;j<3;j++) derivative[3*i+j]*=scales[i];
    }
    return derivative;
}
State add(const State& a,const State& b,double scale) {
    State next{};
    for(int i=0;i<84;i++) next[i]=a[i]+scale*b[i];
    return next;
}
int main(int argc,char** argv) {
    if(argc!=10) return 2;
    double factor=std::stod(argv[6]);
    for(int i=0;i<3;i++){std::ifstream t(argv[7+i],std::ios::binary);tables[i].resize(24001);t.read(reinterpret_cast<char*>(tables[i].data()),sizeof(double)*tables[i].size());if(!t)return 2;}
    std::ifstream graph(argv[1]),initial(argv[2]);
    if(!graph||!initial) return 2;
    int steps=std::stoi(argv[4]);
    Neighbors neighbors;
    for(int i=0;i<28;i++) for(int j=0;j<28;j++) {
        int adjacent;
        if(!(graph>>adjacent)) return 2;
        if(adjacent) neighbors[i].push_back(j);
    }
    std::ifstream scale_file(argv[5]);
    Scales scales;
    for(int i=0;i<28;i++)if(!(scale_file>>scales[i]>>rc[i]>>zrate[i]>>table_id[i])||scales[i]<=0||rc[i]<=0||zrate[i]<=0||table_id[i]<0||table_id[i]>2)return 2;
    State v;
    for(double& value:v) if(!(initial>>value)) return 2;
    const double dt=1./(30000*steps);
    std::ofstream final(std::string(argv[3])+"-final.txt");final.precision(17);
    for(int index=0;index<1;index++){
        double coupling=factor;
        bool retain=index==0||index==9||index==19||index==29;
        std::ofstream result;
        if(retain)result.open(std::string(argv[3])+"-"+std::to_string(index)+".bin",std::ios::binary);
        if(retain&&!result) return 2;
        int burn=0;
        for(int sample=0;sample<30000+burn;sample++) {
        for(int k=0;k<steps;k++) {
            auto a=rhs(v,neighbors,coupling,scales);
            auto b=rhs(add(v,a,dt/2),neighbors,coupling,scales);
            auto c=rhs(add(v,b,dt/2),neighbors,coupling,scales);
            auto d=rhs(add(v,c,dt),neighbors,coupling,scales);
            for(int i=0;i<84;i++) v[i]+=dt*(a[i]+2*b[i]+2*c[i]+d[i])/6;
        }
        for(double value:v) if(!std::isfinite(value)||std::abs(value)>1e6) return 3;
        if(retain&&sample>=burn) {
            for(int i=0;i<28;i++) result.write(reinterpret_cast<const char*>(&v[3*i+1]),sizeof(double));
        }
    }
        if(retain&&!result) return 4;
        final<<index;for(double value:v)final<<" "<<value;final<<"\n";final.flush();
        if(index%20==0)std::cout<<argv[3]<<" "<<index<<"\n"<<std::flush;
    }
    return 0;
}
