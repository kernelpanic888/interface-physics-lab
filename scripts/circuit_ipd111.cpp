// Nominal leaf driven by a measured parent waveform.
#include <array>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
using State=std::array<double,3>;
constexpr double threshold=.7+(.7+9.)*10000./68000.;
constexpr double b=200.*(5000000.*10000./(58000.*100000.)-1.);
State rhs(const State& v,double parent,double k){
    return {-500.*(v[0]+10.*v[1]+20.*v[2]),10000.*v[0]+b*v[1]+2000.*k*(parent-v[1]),
            10000.*(15.*std::max(0.,v[0]-threshold)-v[2])};
}
State add(const State& a,const State& b,double h){return {a[0]+h*b[0],a[1]+h*b[1],a[2]+h*b[2]};}
int main(int argc,char** argv){
    if(argc!=7)return 2;
    std::ifstream f(argv[1],std::ios::binary),init(argv[2]);
    std::ofstream out(argv[3],std::ios::binary);
    double k=std::stod(argv[4]),ratio=std::stod(argv[5]);int steps=std::stoi(argv[6]);
    std::vector<double> parent(30000);
    f.read(reinterpret_cast<char*>(parent.data()),sizeof(double)*parent.size());
    State v;for(double& value:v)if(!(init>>value))return 2;
    if(!f||!out)return 2;
    const double dt=ratio/(30000*steps);
    out.write(reinterpret_cast<char*>(&v[1]),sizeof(double));
    for(int n=0;n<29999;n++){
        double delta=parent[n+1]-parent[n];
        for(int j=0;j<steps;j++){
            double p0=parent[n]+delta*j/steps,pm=parent[n]+delta*(j+.5)/steps,p1=parent[n]+delta*(j+1.)/steps;
            auto a=rhs(v,p0,k),b0=rhs(add(v,a,dt/2),pm,k),c=rhs(add(v,b0,dt/2),pm,k),d=rhs(add(v,c,dt),p1,k);
            for(int i=0;i<3;i++)v[i]+=dt*(a[i]+2*b0[i]+2*c[i]+d[i])/6;
        }
        if(!std::isfinite(v[1]))return 3;
        out.write(reinterpret_cast<char*>(&v[1]),sizeof(double));
    }
}
