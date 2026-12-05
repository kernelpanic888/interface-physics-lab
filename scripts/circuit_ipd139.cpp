#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <algorithm>
using State=std::array<double,3>;
constexpr double threshold=.7+(.7+9.)*10000./68000.;
constexpr double b=200.*(5000000.*10000./(58000.*100000.)-1.);
std::vector<double> table;
double activation(double v){if(table.empty())return 15.*std::max(0.,v-threshold);double f=(v+12)*1000;if(f<0||f>=table.size()-1)return NAN;int i=int(f);return table[i]+(f-i)*(table[i+1]-table[i]);}
double cap=1e99, maxg=0.; long long over7=0,over8=0,over9=0,calls=0;
State rhs(const State& v,double parent,double k){
 double g=activation(v[0]);
 maxg=std::max(maxg,g);++calls;over7+=g>7;over8+=g>8;over9+=g>9;
 return {-500.*(v[0]+10.*v[1]+20.*v[2]),10000.*v[0]+b*v[1]+2000.*k*(parent-v[1]),10000.*(std::min(g,cap)-v[2])};
}
State add(const State&a,const State&b,double h){return {a[0]+h*b[0],a[1]+h*b[1],a[2]+h*b[2]};}
int main(int argc,char**argv){
 if(argc!=10)return 2;
 std::string tp=argv[9];if(tp!="-"){std::ifstream t(tp,std::ios::binary);table.resize(24001);t.read(reinterpret_cast<char*>(table.data()),sizeof(double)*table.size());if(!t)return 2;}
 std::string mode=argv[1];std::ifstream init(argv[3]);std::ofstream out(argv[4],std::ios::binary);
 double k=std::stod(argv[5]),ratio=std::stod(argv[6]);int steps=std::stoi(argv[7]);cap=std::stod(argv[8]);
 bool free=mode=="free";int samples=free?60000:30000;
 std::vector<double>parent(samples,0);
 if(!free){std::ifstream f(argv[2],std::ios::binary);f.read(reinterpret_cast<char*>(parent.data()),sizeof(double)*parent.size());if(!f)return 2;}
 State v;for(double& x:v)if(!(init>>x))return 2;if(!out)return 2;
 double dt=ratio/(30000*steps);
 int written=0;
 if(!free){out.write(reinterpret_cast<char*>(v.data()),sizeof(double)*3);++written;}
 for(int n=0;n<samples-(free?0:1);n++){
  double p=parent[n],delta=free?0:parent[n+1]-p;
  for(int j=0;j<steps;j++){
   auto a=rhs(v,p+delta*j/steps,k);
   auto c=rhs(add(v,a,dt/2),p+delta*(j+.5)/steps,k);
   auto d=rhs(add(v,c,dt/2),p+delta*(j+.5)/steps,k);
   auto e=rhs(add(v,d,dt),p+delta*(j+1.)/steps,k);
   for(int i=0;i<3;i++)v[i]+=dt*(a[i]+2*c[i]+2*d[i]+e[i])/6;
  }
  bool escaped=false;for(double x:v)if(!std::isfinite(x)||std::abs(x)>1e6)escaped=true;
  if(escaped){std::cout<<written<<","<<calls<<","<<over7<<","<<over8<<","<<over9<<","<<maxg<<"\n";return 3;}
  if(!free||n>=30000){out.write(reinterpret_cast<char*>(v.data()),sizeof(double)*3);++written;}
 }
 std::cout<<written<<","<<calls<<","<<over7<<","<<over8<<","<<over9<<","<<maxg<<"\n";
}
