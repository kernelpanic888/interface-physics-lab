// Tangent evolution about the source-supported nominal synchronous orbit.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
using State=std::array<double,3>;
constexpr double threshold=.7+(.7+9.)*10000./68000.;
constexpr double b=200.*(5000000.*10000./(58000.*100000.)-1.);
State rhs(const State& v) {
    return {-500.*(v[0]+10.*v[1]+20.*v[2]),10000.*v[0]+b*v[1],
            10000.*(15.*std::max(0.,v[0]-threshold)-v[2])};
}
State tangent(const State& v,const State& u,double s) {
    return {-500.*u[0]-5000.*u[1]-10000.*u[2],10000.*u[0]+(b-2000.*s)*u[1],
            (v[0]>threshold?150000.:0.)*u[0]-10000.*u[2]};
}
State add(const State& a,const State& b,double h) {
    return {a[0]+h*b[0],a[1]+h*b[1],a[2]+h*b[2]};
}
void advance(State& x,const State& a,const State& b,const State& c,const State& d,double h) {
    for(int i=0;i<3;i++)x[i]+=h*(a[i]+2*b[i]+2*c[i]+d[i])/6.;
}
int main(){
    std::cout<<std::setprecision(17)<<"steps,seed,s,exponent,first_half,second_half\n";
    std::array<State,3> initial={State{.1,.1,0},State{1,-1,0},State{-2,1,.1}};
    for(int steps:{4,8}) for(int seed=0;seed<3;seed++){
        double h=1./(30000*steps);
        State v=initial[seed];
        std::array<State,121> u;
        for(auto& x:u)x={1.,0.,0.};
        std::array<double,121> sums{},first{};
        for(int sample=0;sample<105000;sample++){
            for(int k=0;k<steps;k++){
                auto a=rhs(v); auto v2=add(v,a,h/2);
                auto b=rhs(v2); auto v3=add(v,b,h/2);
                auto c=rhs(v3); auto v4=add(v,c,h);
                auto d=rhs(v4);
                if(sample>=30000)for(int j=0;j<=120;j++){
                    double s=j/10.;
                    auto aa=tangent(v,u[j],s);
                    auto bb=tangent(v2,add(u[j],aa,h/2),s);
                    auto cc=tangent(v3,add(u[j],bb,h/2),s);
                    auto dd=tangent(v4,add(u[j],cc,h),s);
                    advance(u[j],aa,bb,cc,dd,h);
                }
                advance(v,a,b,c,d,h);
            }
            if(sample>=30000 && (sample+1)%300==0){
                for(int j=0;j<=120;j++){
                    double norm=std::hypot(u[j][0],u[j][1],u[j][2]);
                    if(!(norm>0)||!std::isfinite(norm))throw std::runtime_error("invalid tangent norm");
                    if(sample>=45000){sums[j]+=std::log(norm);if(sample<75000)first[j]+=std::log(norm);}
                    for(double& x:u[j])x/=norm;
                }
            }
        }
        for(int j=0;j<=120;j++)std::cout<<steps<<','<<seed<<','<<j/10.<<','<<sums[j]/2<<','<<first[j]<<','<<sums[j]-first[j]<<'\n';
    }
}
