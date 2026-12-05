#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <algorithm>
using State=std::array<double,3>;
constexpr double threshold=.7+(.7+9.)*10000./68000.;
double b=200.*(5000000.*10000./(58000.*100000.)-1.);
std::vector<double> table;
double zrate=1.;
double nonlin(double v){
 if(table.empty())return 15.*std::max(0.,v-threshold);
 double f=(v+12)*1000;
 if(f<0||f>=table.size()-1)return NAN;
 int i=int(f);return table[i]+(f-i)*(table[i+1]-table[i]);
}
State rhs(const State& v){return {-500.*(v[0]+10.*v[1]+20.*v[2]),10000.*v[0]+b*v[1],10000.*zrate*(nonlin(v[0])-v[2])};}
State add(const State&a,const State&b,double h){return {a[0]+h*b[0],a[1]+h*b[1],a[2]+h*b[2]};}
int main(int argc,char**argv){
 if(argc!=7)return 2;
 b=200.*(5000000.*10000./(std::stod(argv[5])*1000.*100000.)-1.);
 zrate=std::stod(argv[6]);
 std::string tab=argv[1];if(tab!="-"){std::ifstream f(tab,std::ios::binary);table.resize(24001);f.read(reinterpret_cast<char*>(table.data()),sizeof(double)*table.size());if(!f)return 2;}
 std::ifstream init(argv[2]);std::ofstream out(argv[3],std::ios::binary);
 int steps=std::stoi(argv[4]);State v;for(double& x:v)if(!(init>>x))return 2;if(!out)return 2;
 double dt=1./(30000*steps);
 int written=0;
 for(int n=0;n<60000;n++){
  for(int j=0;j<steps;j++){
   auto a=rhs(v),c=rhs(add(v,a,dt/2)),d=rhs(add(v,c,dt/2)),e=rhs(add(v,d,dt));
   for(int i=0;i<3;i++)v[i]+=dt*(a[i]+2*c[i]+2*d[i]+e[i])/6;
  }
  bool escaped=false;for(double x:v)if(!std::isfinite(x)||std::abs(x)>1e6)escaped=true;
  if(escaped){std::cout<<written<<","<<n<<"\n";return 3;}
  if(n>=30000){out.write(reinterpret_cast<char*>(v.data()),sizeof(double)*3);++written;}
 }
 std::cout<<written<<","<<60000<<"\n";
}
