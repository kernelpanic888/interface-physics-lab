// Independent direct integration of the two-node exchange motif.
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <algorithm>
using State=std::array<double,6>;
constexpr double threshold=.7+(.7+9.)*10000./68000.;
constexpr double b=200.*(5000000.*10000./(58000.*100000.)-1.);
State rhs(const State& v,double k){
    State d{};
    for(int i=0;i<2;i++){
        int j=3*i,other=3*(1-i);
        double x=v[j],y=v[j+1],z=v[j+2];
        d[j]=-500.*(x+10.*y+20.*z);
        d[j+1]=10000.*x+b*y+2000.*k*(v[other+1]-y);
        d[j+2]=10000.*(15.*std::max(0.,x-threshold)-z);
    }
    return d;
}
State add(const State& a,const State& b,double s){
    State v;for(int i=0;i<6;i++)v[i]=a[i]+s*b[i];return v;
}
int main(int argc,char** argv){
    if(argc!=5)return 2;
    std::ifstream initial(argv[1]);
    State v;for(double& a:v)if(!(initial>>a))return 2;
    double k=std::stod(argv[2]),period=std::stod(argv[3]);
    int steps=std::stoi(argv[4]);double dt=1./(30000*steps);
    std::cout<<std::setprecision(17);
    for(int n=0;n<std::ceil(100*period/dt);n++){
        State before=v;
        auto a=rhs(v,k),b=rhs(add(v,a,dt/2),k),c=rhs(add(v,b,dt/2),k),d=rhs(add(v,c,dt),k);
        for(int i=0;i<6;i++)v[i]+=dt*(a[i]+2*b[i]+2*c[i]+d[i])/6;
        if(before[1]<0&&v[1]>=0){
            double f=-before[1]/(v[1]-before[1]);
            std::cout<<(n+f)*dt;
            for(int i=0;i<6;i++)std::cout<<','<<before[i]+f*(v[i]-before[i]);
            std::cout<<'\n';
        }
    }
}
