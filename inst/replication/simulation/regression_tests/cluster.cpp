// Hartigan-Wong two-stage k-means (AS 136), independent C++ implementation.
// The first start uses the class means of the spectral scores (LPKsample).
// Later starts use samples without replacement. No class labels are used
// to pick between starts. The objective is ordinary within-cluster SSE.
#include <array>
#include <cmath>
#include <limits>
#include <algorithm>
#include <random>
#include <numeric>
#include <cstring>
#include <cstdint>
template<int K> struct CenterSet {
  static constexpr int D=K-1;
  using Point=std::array<double,D>;
  Point ctr[K];
  int count[K];
  int n;
  const Point *x;
  int lab[1024],runner[1024],last[K],active[K];
  double out[K],in[K],saved[1024];
  inline double sq(int i,int q)const{
     double a=0;
     for(int h=0;h<D;h++){double u=x[i][h]-ctr[q][h];a+=u*u;}
     return a;
  }
  inline void update(int q){
      double w=count[q];out[q]=w>1?w/(w-1.):1e30;in[q]=w/(w+1.);
  }
  inline void transfer(int i,int a,int b){
      double r=1./(count[a]-1.),s=1./(count[b]+1.);
      for(int h=0;h<D;h++){
         ctr[a][h]=(ctr[a][h]*count[a]-x[i][h])*r;
         ctr[b][h]=(ctr[b][h]*count[b]+x[i][h])*s;
      }
      --count[a]; ++count[b]; update(a);update(b);
      lab[i]=b;runner[i]=a;
  }
  double refine(){
      Point sum[K]={};
      memset(count,0,sizeof(count));
      for(int i=0;i<n;i++){
           double best=sq(i,0),next=sq(i,1);
           int a=0,b=1;
           if(best>next){std::swap(a,b);std::swap(best,next);}
           for(int q=2;q<K;q++){
              double t=sq(i,q); if(t<next){
                if(t<best){next=best; b=a;best=t;a=q;} else {next=t;b=q;}
              }
           }
           lab[i]=a;runner[i]=b;count[a]++;
           for(int h=0;h<D;h++)sum[a][h]+=x[i][h];
      }
      for(int q=0;q<K;q++){
         if(!count[q])return 1e30;
         for(int h=0;h<D;h++)ctr[q][h]=sum[q][h]/count[q];
         update(q); active[q]=n+1; last[q]=-1;
      }
      int clean=0;
      for(int passes=0;passes<50;passes++){
         for(int i=0;i<n;i++){
             clean++;
             int a=lab[i],b=runner[i];
             if(count[a]>1) {
               if(last[a]!=0)saved[i]=sq(i,a)*out[a];
               double best=sq(i,b)*in[b];
               for(int q=0;q<K;q++)if(q!=a && q!=runner[i] && (i+1<active[a] || i+1<active[q])){
                  double t=sq(i,q)*in[q]; if(t<best){best=t;b=q;}
               }
               if(best<saved[i]){
                  clean=0;
                  active[a]=active[b]=i+1+n;
                  last[a]=last[b]=i+1;
                  transfer(i,a,b);
               }else runner[i]=b;
             }
             if(clean==n)goto final;
         }
         for(int q=0;q<K;q++)active[q]-=n;
         int idle=0;
         for(int t=1,i=0;t<50*n;t++,i=(i+1==n?0:i+1)){
              idle++;
              int a=lab[i],b=runner[i];
              if(count[a]>1){
                if(t<=last[a])saved[i]=sq(i,a)*out[a];
                if((t<last[a]|| t<last[b]) && sq(i,b)*in[b]<saved[i]){
                   idle=clean=0;
                   active[a]=active[b]=n+1;
                   last[a]=last[b]=n+t;
                   transfer(i,a,b);
                }
              }
              if(idle>=n)break;
         }
         if(K==2)break;
         for(int q=0;q<K;q++)last[q]=0;
      }
    final:
      double val=0.;
      for(int i=0;i<n;i++) val+=sq(i,lab[i]);
      return val;
  }
  double run(int n_,const double *x_,const int* sizes,uint64_t seed,int starts,int *bestlab){
      std::mt19937_64 rng(seed);
      n=n_; x=reinterpret_cast<const Point*>(x_);
      double best=1e30;
      std::uniform_int_distribution<int> uniform(0,n-1);
      int ok=0;
      for(int j=0;j<starts+30 && ok<starts;j++){
         if(j==0){
            int i=0;
            for(int q=0;q<K;q++){
               Point a={};
               for(int z=0;z<sizes[q];z++,i++)for(int h=0;h<D;h++) a[h]+=x[i][h];
               for(int h=0;h<D;h++)ctr[q][h]=a[h]/sizes[q];
            }
         }else{
            int center[K];int q=0;
            while(q<K){
                int i=uniform(rng);bool duplicate=false;
                for(int u=0;u<q;u++)if(center[u]==i) duplicate=true;
                if(!duplicate){center[q]=i;ctr[q++]=x[i];}
            }
         }
         double v=refine();
         if(v>=1e30)continue;
         ok++;
         if(v<best) { best=v; memcpy(bestlab,lab,n*sizeof(int)); }
      }
      return ok==starts ? best : -1.;
  }
};
extern "C" double optimize(int k,int n,const double*x,const int*sizes,uint64_t seed,int starts,int*lab) {
 if(n>1024)return -1.;
 if(k==2){CenterSet<2>a;return a.run(n,x,sizes,seed,starts,lab);}
 if(k==6){CenterSet<6>a;return a.run(n,x,sizes,seed,starts,lab);}
 return -1.;
}
