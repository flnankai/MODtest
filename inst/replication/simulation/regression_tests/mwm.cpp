// Min-cost perfect matching by primal-dual alternating tree and odd cycle contraction
#include <bits/stdc++.h>
using namespace std;
using I=long long;
const I inf=1LL<<60;
struct Edge{int a,b; Edge rev()const{return {b,a};}};
struct Node{
 int base=-1,s=0; I z=0;
 vector<int> sub,leaves;vector<Edge> arc;Edge pred={-1,-1};
};
struct Solver{
 int n; I *d,*slack;
 vector<I> data,D,S;
 vector<int> top,from,mate,available,stackS,trail;
 vector<Node> node; I h;
 int contractions=0,expansions=0,events=0;
 Solver(int n):n(n),data(n*n),D(n),S(n),top(n),from(n),mate(n,-1),node(2*n){
   d=D.data();slack=S.data();
   for(int i=0;i<n;i++){node[i].leaves={i};node[i].base=top[i]=i;available.push_back(2*n-1-i);}
 }
 I* C(int u){return data.data()+n*u;}
 void start(const double* a,double scale){
   vector<I> rad(n);
   for(int i=0;i<n;i++){
     double sum=0;for(int j=0;j<n;j++)sum+=a[i*n+j];
     rad[i]=llrint(scale*sum/n);
   }
   for(int i=0;i<n;i++){
      I* c=C(i);I low=inf;
      for(int j=0;j<n;j++){
         I aij=(j<i?C(j)[i]/8:llrint(a[i*n+j]*scale));
         c[j]=(i==j?inf/2:8*aij);
         if(i!=j)low=min(low,aij-rad[j]);
      }
      d[i]=4*(rad[i]+low);
   }
   for(int i=0;i<n;i++)if(mate[i]<0){
       I t=inf;int k=-1;I* c=C(i);
       for(int j=0;j<n;j++){
          I w=c[j]-d[j];
          if(w<t||(w==t&&mate[j]<0))t=w,k=j;
       }
       d[i]=t;
       if(mate[k]<0)mate[k]=i,mate[i]=k;
   }
 }
 // Warm start with the optimal cycle cover, symmetrizing the assignment dual.
 void cyclecover(){
    vector<I> v(D),dist(n);
    vector<int> M(mate),col(mate),pred(n),marked(n,0),seen;
    for(int i=0;i<n;i++)if(M[i]<0){
       seen.clear();
       I* ci=C(i);
       for(int j=0;j<n;j++)dist[j]=ci[j]-v[j],pred[j]=i;
       for(;;){
          I q=inf;int y=-1;
          for(int j=0;j<n;j++)if(!marked[j] && dist[j]<q){q=dist[j];y=j;}
          if(col[y]==-1){
             for(int j:seen){v[j]-=q-dist[j];marked[j]=0;}
             while(y>=0){
                int u=pred[y],last=M[u];
                col[y]=u;M[u]=y;y=last;
             }
             break;
          }
          marked[y]=1;seen.push_back(y);int u=col[y];
          I *c=C(u);I base=q-c[y]+v[y];
          for(int j=0;j<n;j++){
             I r=base+c[j]-v[j];
             if(r<dist[j])dist[j]=r,pred[j]=u;
          }
       }
    }
    for(int i=0;i<n;i++){
       d[i]=(C(i)[M[i]]-v[M[i]]+v[i])/2;
       mate[i]=-1;
    }
    for(int i=0;i<n;i++)if(!marked[i]){
       int x=i;seen.clear();
       do{seen.push_back(x);marked[x]=1;x=M[x];}while(x!=i);
       int m=seen.size();
       for(int j=m%2;j<m;j+=2){
           x=seen[j];int y=seen[j+1];mate[x]=y;mate[y]=x;
       }
       if(m%2){
          int b=available.back();available.pop_back();
          auto &q=node[b];q.base=i;q.leaves=q.sub=seen;
          for(int x:seen){q.arc.push_back({x,M[x]});top[x]=b;}
       }
    }
 }
 void flip(int b,int t,int u){
    Node &x=node[b];int old=x.s;
    if(b>=n)x.z+=h*(old-t);
    x.s=t;I shifted=h*(old-t);
    for(int i:x.leaves){top[i]=u;d[i]+=shifted;slack[i]-=shifted;}
 }
 void rows(int at){
   for(int i=at;i<(int)stackS.size();i++){
     int u=stackS[i];I* c=C(u);int b=top[u];I y=d[u];
     for(int j=0;j<n;j++){
       I s=c[j]-y-d[j];
       if(s<slack[j] && top[j]!=b)slack[j]=s,from[j]=u;
     }
   }
 }
 void label(int b,int sign,Edge pred){
    node[b].pred=pred;flip(b,sign,b);
    if(sign==1)for(int v:node[b].leaves)stackS.push_back(v);
 }
 int ancestor(int i,int j){
   trail.clear();
   while(i>=0){
     trail.push_back(i);int u=node[i].pred.a;i=u<0?-1:top[u];
   }
   for(;;){
     if(find(trail.begin(),trail.end(),j)!=trail.end())return j;
     j=top[node[j].pred.a];
   }
 }
 void contract(int u,int v){
    int x=top[u],y=top[v],r=ancestor(x,y),b=available.back();available.pop_back();
    contractions++;
    Node &z=node[b];z.sub.clear();z.arc.clear();z.leaves.clear();
    z.base=node[r].base;z.pred=node[r].pred;z.z=-h;z.s=1;
    while(x!=r){
      z.sub.push_back(x);z.arc.push_back(node[x].pred);
      x=top[node[x].pred.a];
    }
    z.sub.push_back(r);reverse(z.sub.begin(),z.sub.end());reverse(z.arc.begin(),z.arc.end());
    z.arc.push_back({u,v});
    while(y!=r){
      z.sub.push_back(y);z.arc.push_back(node[y].pred.rev());
      y=top[node[y].pred.a];
    }
    int at=stackS.size();
    for(int w:z.sub){
       Node &p=node[w];
       z.leaves.insert(z.leaves.end(),p.leaves.begin(),p.leaves.end());
       if(p.s==-1)stackS.insert(stackS.end(),p.leaves.begin(),p.leaves.end());
       if(w>=n)p.z+=p.s*h;
       I add=(p.s-1)*h;
       for(int i:p.leaves){top[i]=b;d[i]+=add;slack[i]-=add;}
       p.s=0;
    }
    rows(at);
 }
 int child(int b,int u){
    int j=0;
    for(int w:node[b].sub){
      auto &v=node[w].leaves;
      if(find(v.begin(),v.end(),u)!=v.end())return j;
      j++;
    }
    throw 1;
 }
 void expand(int b){
    Node &z=node[b];int m=z.sub.size();int j=child(b,z.pred.b);
    expansions++;
    for(int w:z.sub){
       for(int i:node[w].leaves){top[i]=w;d[i]-=h;slack[i]+=h;}
    }
    int at=stackS.size(),sign=-1;Edge e=z.pred;
    int dir=(j%2==0?-1:1);
    for(;;){
       label(z.sub[j],sign,e);
       if(j==0)break;
       int k=(j+m+dir)%m;
       e=dir==1?z.arc[j]:z.arc[k].rev();j=k;sign=-sign;
    }
    z.s=0;z.base=-1;z.z=0;available.push_back(b);
    rows(at);
 }
 void expose(int b,int u){
    Node &z=node[b];if(z.base==u)return;
    int j=child(b,u),m=z.sub.size();int dir=(j%2==0?-1:1);
    expose(z.sub[j],u);
    int k=j;
    while(k!=0){
       int l=(k+m+dir)%m,t=(l+m+dir)%m;
       Edge e=dir==1?z.arc[l]:z.arc[t].rev();
       expose(z.sub[l],e.a);expose(z.sub[t],e.b);
       mate[e.a]=e.b;mate[e.b]=e.a;
       k=t;
    }
    rotate(z.sub.begin(),z.sub.begin()+j,z.sub.end());
    rotate(z.arc.begin(),z.arc.begin()+j,z.arc.end());
    z.base=u;
 }
 void augment(Edge e){
    int v=e.b;
    expose(top[v],v);
    for(;;){
      int u=e.a,b=top[u];
      Edge prior=node[b].pred;
      expose(b,u);mate[u]=v;mate[v]=u;
      if(prior.a<0)return;
      int w=top[prior.a];e=node[w].pred;v=e.b;
      expose(w,v);
    }
 }
 void solve(int root){
    h=0;stackS.clear();fill(S.begin(),S.end(),inf);
    label(top[root],1,{-1,-1});rows(0);
    for(int it=0;it<10*n;it++){
       events++;
       I a=inf/4;int j=-1,ex=-1;
       for(int i=0;i<n;i++){
          int b=top[i],t=node[b].s;
          if(t==-1){
             if(b>=n && node[b].z<a) a=node[b].z,ex=b;
             continue;
          }
          I step=(slack[i]>>t);
          if(step>=a)continue;
          if(top[from[i]]==b){
             I best=inf;int id=-1;
             for(int u:stackS)if(top[u]!=b){
                I dd=C(i)[u]-d[u]-d[i];
                if(dd<best)best=dd,id=u;
             }
             slack[i]=best;from[i]=id;step=best>>t;
             if(step>=a)continue;
          }
          a=step;j=i;ex=-1;
       }
       if(a<h||a>=inf/4)throw 2;
       h=a;
       if(ex>=0){expand(ex);continue;}
       int u=from[j],b=top[j];
       if(node[b].s==1){contract(u,j);continue;}
       int v=node[b].base,w=mate[v];
       if(w<0){
          augment({u,j});
          for(int i=0;i<n;i++){
            int k=top[i];Node &q=node[k];
            if(q.s)flip(k,0,k);
          }
          return;
       }
       label(b,-1,{u,j});
       int at=stackS.size(); label(top[w],1,{v,w});rows(at);
    }
    throw 3;
 }
 int run(const double *a,double scale,int *out,I *diag){
   start(a,scale);cyclecover();
   for(int i=0;i<n;i++)if(mate[i]<0)solve(i);
   I dual=0,primal=0;
   for(int i=0;i<n;i++){
     int j=mate[i];
     if(j<0||j==i||mate[j]!=i)return 4;
     if(i<j)primal+=C(i)[j];
     dual+=d[i];out[i]=j;
   }
   for(int b=n;b<2*n;b++)if(node[b].base>=0){
     auto &q=node[b];if(q.z<0)return 5;
     dual-=(I)(q.leaves.size()-1)*q.z;
     if(q.z>0)for(int i:q.leaves)for(int j:q.leaves)C(i)[j]+=2*q.z;
   }
   if(dual!=primal)return 6;
   for(int i=0;i<n;i++){
     I* c=C(i);
     for(int j=0;j<i;j++)if(c[j]<d[i]+d[j])return 7;
   }
   diag[0]=primal/2;diag[1]=contractions;diag[2]=expansions;diag[3]=events;
   return 0;
 }
};
extern "C" int perfect(int n,const double *a,double sc,int *out,I *diag){
 try{return Solver(n).run(a,sc,out,diag);}catch(int e){return e;}
}
