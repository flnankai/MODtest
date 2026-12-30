/* Norms of transformed centered neighborhood rows, NumPy fallback in ca_mod.py */
#include <math.h>
#include <stdlib.h>
void norms(int n,int J,const long long *ord,const long long *a,const double *B,const double *mu,double *out){
 double *z=calloc(n,sizeof(double));
 for(int k=0;k<J;k++){
  int r=a[k],stop=a[k+1];
  const double *row=B+n*ord[r];
  for(int j=0;j<n;j++) z[j]=row[j];
  for(int i=r+1;i<stop;i++){
   row=B+n*ord[i]; double m=i-r, sm=0;
   for(int j=0;j<n;j++){double b=row[j],x=m*b-z[j];sm+=x*x;z[j]+=b;}
   out[i]=sm/(m*(m+1.));
  }
  double m=stop-r,sm=0;
  for(int j=0;j<n;j++){double x=z[j]-m*mu[j];sm+=x*x;}
  out[r]=sm/m;
 }
 free(z);
}
