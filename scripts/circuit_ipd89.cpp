// Nominal circuit equations from PMC6961064, Eq. (1)-(3), Table 1.
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
using State = std::array<double,3>;

State rhs(const State& v,double rc) {
    constexpr double threshold = 0.7 + (0.7 + 9.0)*10000.0/68000.0;
    double g = 15.0*std::max(0.0,v[0]-threshold);
    return {-500.0*(v[0]+10.0*v[1]+20.0*v[2]),
            -200.0*(-50.0*v[0]+(1.0-5000000.0*10000.0/(rc*100000.0))*v[1]),
            10000.0*(g-v[2])};
}

State add(const State& a,const State& b,double scale) {
    return {a[0]+scale*b[0],a[1]+scale*b[1],a[2]+scale*b[2]};
}

State rk4(const State& v,double dt,double rc) {
    auto a=rhs(v,rc);
    auto b=rhs(add(v,a,dt/2),rc);
    auto c=rhs(add(v,b,dt/2),rc);
    auto d=rhs(add(v,c,dt),rc);
    State next{};
    for (int i=0;i<3;i++) next[i]=v[i]+dt*(a[i]+2*b[i]+2*c[i]+d[i])/6;
    return next;
}

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    std::array<State,3> initial={State{.1,.1,0},State{1,-1,0},State{-2,1,.1}};
    for (int quarter=216;quarter<=248;quarter++) {
        const int steps=8;
        double rc=quarter*250.;
        for (int seed=0;seed<3;seed++) {
            State v=initial[seed];
            std::ofstream file(std::string(argv[1])+"/rc"+std::to_string(quarter)+"-"+std::to_string(seed)+".bin",std::ios::binary);
            if (!file) throw std::runtime_error("output unavailable");
            double dt=1.0/(30000*steps);
            for (int sample=0;sample<60000;sample++) {
                for (int k=0;k<steps;k++) v=rk4(v,dt,rc);
                bool escaped=false;
                for (double value:v) if (!std::isfinite(value) || std::abs(value)>1e6) escaped=true;
                if (escaped) {
                    std::cout << quarter << "," << seed << "," << sample << "," << (sample+1)/30000.0 << ",escape\n";
                    break;
                }
                if (sample==59999) std::cout << quarter << "," << seed << "," << sample << ",2,complete\n";
                if (sample>=30000) file.write(reinterpret_cast<const char*>(v.data()),sizeof(double)*3);
            }
        }
    }
}
