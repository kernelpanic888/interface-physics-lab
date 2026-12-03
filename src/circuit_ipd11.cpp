// IPD-11 source-derived five-node Rössler-like circuit, SI units.
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <cstdlib>
using S=std::array<double,15>;
S rhs(const S& x,const std::array<double,5>& omega,double k,double sign){
 S y{};
 for(int i=0;i<5;i++){
  double a=x[3*i],b=x[3*i+1],c=x[3*i+2],diff=0;
  if(i)diff+=x[3*(i-1)+1]-b;
  if(i<4)diff+=x[3*(i+1)+1]-b;
  double G=std::max(0.,15*a-9*150/68.-.7*(150/68.+15));
  y[3*i]=omega[i]*(-500*a-5000*b-10000*c);
  y[3*i+1]=omega[i]*(sign*10000*a+((5e6*1e4)/(58e3*1e5)-1)/.005*b+2000*k*diff);
  y[3*i+2]=omega[i]*10000*(G-c);
 }
 return y;
}
int main(int argc,char**argv){
 if(argc!=8)return 2;
 std::ifstream in(argv[1],std::ios::binary);S x;std::array<double,5>w;
 in.read((char*)x.data(),sizeof(x));in.read((char*)w.data(),sizeof(w));if(!in)return 3;
 double sign=std::stod(argv[7]);double k=std::stod(argv[3]);int sub=std::stoi(argv[4]),count=std::stoi(argv[5]);bool full=std::stoi(argv[6]);double dt=1./30000/sub;
 std::ofstream out(argv[2],std::ios::binary);if(!out)return 4;
 for(int t=0;t<count;t++){
  if(full)out.write((char*)x.data(),sizeof(x));else for(int i=0;i<5;i++)out.write((char*)&x[3*i+1],sizeof(double));
  for(int s=0;s<sub;s++){
   S a=rhs(x,w,k,sign),z,b,c,d;
   for(int j=0;j<15;j++)z[j]=x[j]+.5*dt*a[j];b=rhs(z,w,k,sign);
   for(int j=0;j<15;j++)z[j]=x[j]+.5*dt*b[j];c=rhs(z,w,k,sign);
   for(int j=0;j<15;j++)z[j]=x[j]+dt*c[j];d=rhs(z,w,k,sign);
   for(int j=0;j<15;j++){x[j]+=dt*(a[j]+2*b[j]+2*c[j]+d[j])/6;if(!std::isfinite(x[j])||std::abs(x[j])>1e6)return 5;}
  }
 }
 return out?0:6;
}
