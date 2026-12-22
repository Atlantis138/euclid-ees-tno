// Fixed-step RK4 test particle. DE440s positions at nodes and half steps.
#include <cmath>
#include <cstring>
static void deriv(const double* s,const double* ep,const double* mu,double* f) {
 for(int i=0;i<3;i++){ f[i]=s[3+i]; f[i+3]=0; }
 for(int k=0;k<5;k++){
  double r2=0, x[3];
  for(int i=0;i<3;i++){x[i]=ep[3*k+i]-s[i];r2+=x[i]*x[i];}
  double fac=mu[k]/(r2*std::sqrt(r2));
  for(int i=0;i<3;i++)f[i+3]+=x[i]*fac;
 }
}
extern "C" void steps(double* s,const double* ep, const double* mu, double h,int n){
 double f[4][6], y[6];
 for(int j=0;j<n;j++,ep+=30){
  deriv(s,ep,mu,f[0]);
  for(int k=1;k<=3;k++){
   for(int i=0;i<6;i++)y[i]=s[i]+h*(k==3?1:0.5)*f[k-1][i];
   deriv(y,ep+(k==3?30:15),mu,f[k]);
  }
  for(int i=0;i<6;i++)s[i]+=(h/6)*(f[0][i]+2*f[1][i]+2*f[2][i]+f[3][i]);
 }
}
