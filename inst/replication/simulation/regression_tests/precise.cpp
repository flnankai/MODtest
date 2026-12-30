#include <cmath>
#include <cstring>
#include <cstdlib>
#include <algorithm>
extern "C" void scipy_cblas_dsyrk(int,int,int,int,int,double,const double*,int,double,double*,int);
extern "C" void prepare(int n,int p,double *z,double *W,double *di){
   // Lower triangle and its row sums
   for(int i=0;i<n;i++){
     double *r=z+i*p,sum=0.;
     for(int j=0;j<p;j++)sum+=r[j]*r[j];
     double inv=1./std::sqrt(sum);
     for(int j=0;j<p;j++)r[j]*=inv;
   }
   scipy_cblas_dsyrk(101,122,111,n,p,1,z,p,0,W,n);
   memset(di,0,n*sizeof(double));
   for(int i=0;i<n;i++){
      double*s=W+i*n;s[i]=0.;
      double sum=0.;
      for(int j=0;j<i;j++){
          double a=s[j]+.5;a*=a;s[j]=a;sum+=a;di[j]+=a;
      }
      di[i]+=sum;
   }
   double vol=0.;for(int i=0;i<n;i++)vol+=di[i];
   double u[1024];
   for(int i=0;i<n;i++){u[i]=std::sqrt(di[i]/vol);di[i]=1./std::sqrt(di[i]);}
   for(int i=0;i<n;i++){
     double*s=W+i*n;
     for(int j=0;j<=i;j++)s[j]=s[j]*(di[i]*di[j])-u[i]*u[j];
   }
}
