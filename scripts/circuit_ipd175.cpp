#include <array>
#include <cmath>
#include <fstream>
#include <vector>
#include <algorithm>
static std::vector<double> table;
static double b,rate,eta=1.;
extern "C" void set_eta(double value){eta=value;}
extern "C" int initialize(const char* filename,double rc,double zrate){
 std::ifstream f(filename,std::ios::binary);table.resize(24001);f.read(reinterpret_cast<char*>(table.data()),sizeof(double)*table.size());
 b=200.*(5000000.*10000./(rc*1000.*100000.)-1.)/10000.;rate=zrate;return f?0:1;
}
template<size_t N> using Q=std::array<double,N>;
static bool activation(double x,double& g,double& derivative){
 double f=(x+12)*1000;if(!(f>=0&&f<table.size()-1))return false;
 int i=int(f);double d=table[i+1]-table[i];g=table[i]+(f-i)*d;derivative=d*1000.;return true;
}
template<size_t N> bool rhs(const Q<N>& v,Q<N>& r,double k){
 double J[6][6]{};
 for(int j=0;j<2;j++){
  int a=3*j,c=3*(1-j);double g,d;
  if(!activation(v[a],g,d))return false;
  r[a]=-.05*(v[a]+10*v[a+1]+20*v[a+2]);
  r[a+1]=v[a]+b*v[a+1]+.2*k*(v[c+1]-v[a+1]);
  r[a+2]=rate*(g-v[a+2]);
  if constexpr(N==42){
   J[a][a]=-.05;J[a][a+1]=-.5;J[a][a+2]=-1.;
   J[a+1][a]=1.;J[a+1][a+1]=b-.2*k;J[a+1][c+1]=.2*k*eta;
   J[a+2][a]=rate*d;J[a+2][a+2]=-rate;
  }
 }
 if constexpr(N==42)for(int i=0;i<6;i++)for(int j=0;j<6;j++){
  double sum=0;for(int l=0;l<6;l++)sum+=J[i][l]*v[6+l*6+j];r[6+6*i+j]=sum;
 }
 return true;
}
template<size_t N> bool step(Q<N>& v,double dt,double k){
 Q<N>a{},bb{},c{},d{},z{};
 if(!rhs(v,a,k))return false;
 for(size_t i=0;i<N;i++)z[i]=v[i]+dt*a[i]/2;
 if(!rhs(z,bb,k))return false;
 for(size_t i=0;i<N;i++)z[i]=v[i]+dt*bb[i]/2;
 if(!rhs(z,c,k))return false;
 for(size_t i=0;i<N;i++)z[i]=v[i]+dt*c[i];
 if(!rhs(z,d,k))return false;
 for(size_t i=0;i<N;i++){v[i]+=dt*(a[i]+2*bb[i]+2*c[i]+d[i])/6;if(!std::isfinite(v[i]))return false;}
 return true;
}
template<size_t N> int integrate(double k,const double* initial,double T,int substeps,double* final,double* M){
 if(!(T>0&&T<100&&substeps>0))return 1;
 Q<N>v{};for(int i=0;i<6;i++)v[i]=initial[i];
 if constexpr(N==42)for(int i=0;i<6;i++)v[6+i*6+i]=1;
 int n=int(std::ceil(T*3*substeps));double dt=T/n;
 for(int i=0;i<n;i++)if(!step(v,dt,k))return 2;
 for(int i=0;i<6;i++)final[i]=v[i];
 if constexpr(N==42)for(int i=0;i<36;i++)M[i]=v[i+6];
 return 0;
}
extern "C" int flow(double k,const double* initial,double T,int substeps,double* final,double* M){
 return M?integrate<42>(k,initial,T,substeps,final,M):integrate<6>(k,initial,T,substeps,final,nullptr);
}
extern "C" int trace(double k,const double* initial,double T,int substeps,int count,double* y){
 Q<6>v{};for(int i=0;i<6;i++)v[i]=initial[i];
 int n=int(std::ceil(T*3*substeps/count));double dt=T/(n*count);
 for(int j=0;j<count;j++){
  y[2*j]=v[1];y[2*j+1]=v[4];
  for(int k0=0;k0<n;k0++)if(!step(v,dt,k))return 2;
 }
 return 0;
}
