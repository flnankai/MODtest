// Single sorted pass over undirected edges. At a given layer, only edges
// rejected by all previous layers reach the Kruskal scan for that layer.
#include <algorithm>
#include <cstdint>
static inline int root(int *p, int v) {
    while(p[v]>=0) {
        if(p[p[v]]>=0) p[v]=p[p[v]];
        v=p[v];
    }
    return v;
}
extern "C" int build(const int n,const int n1,const int *i1,const int *i2,
                     const int64_t *order, int *res,int *sel) {
    if (!(0<n1 && n1<n && n<=300)) return -1;
    int parents[15][300],deg[300]={};
    for(auto &a:parents) std::fill(a,a+n,-1);
    int r1=0,r2=0,edges=0,first=0;
    for(int q=0;q<n*(n-1)/2 && first<15;++q) {
        int k=order[q], i=i1[k],j=i2[k];
        for(int h=first;h<15;h++){
            int *p=parents[h];
            int a=root(p,i),b=root(p,j);
            if(a==b) continue;
            if(p[a]>p[b]) std::swap(a,b);
            p[a]+=p[b]; p[b]=a;
            if(p[a]==-n && h==first) ++first;
            if(sel) sel[k]=h+1;
            ++deg[i];++deg[j];++edges;
            r1+=(i<n1 && j<n1); r2+=(i>=n1 && j>=n1);
            break;
        }
    }
    int adjacent=0;
    for(int i=0;i<n;++i)adjacent+=deg[i]*(deg[i]-1);
    res[0]=edges;res[1]=adjacent;res[2]=r1;res[3]=r2;
    return 15*(n-1)-edges;
}
