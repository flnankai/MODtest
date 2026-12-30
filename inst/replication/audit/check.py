"""Algebra checks by full enumeration. Run with Python 3 and NumPy."""
import numpy as np
from itertools import combinations, product
from math import prod
def labels(ns,idx,g,k=0):
    if k+1==len(ns):
        g[list(idx)]=k
        yield g.copy()
    else:
        for ii in combinations(sorted(idx),ns[k]):
            g[list(ii)]=k
            yield from labels(ns,idx-set(ii),g,k+1)
def moment(A,a,sizes):
    n=len(A); N=n-1; K=len(sizes); pi=sizes/n; D=A.sum(1)
    H=.5*(a[:,None]+a[None,:])*A
    h=H.sum(1); z=(h-h.sum()/(2*N))/(n-2)
    H0=H-z[:,None]-z[None,:];np.fill_diagonal(H0,0)
    lin=2*z-a*D/N
    assert np.allclose(H0.sum(1),0) and abs(lin.sum())<1e-10
    assert np.allclose((H0**2).sum(),a@h-2*z@h)
    falling=lambda u,r:prod(u-i for i in range(r))
    def er(r):
        t=sum(falling(s,r)/p**2 for s,p in zip(sizes,pi))
        if r==4:
            t+=sum(falling(sizes[i],2)*falling(sizes[j],2)/(pi[i]*pi[j]) for i in range(K) for j in range(K) if i!=j)
        return t/falling(n,r)
    return 2*(er(2)-2*er(3)+er(4))*np.sum(H0**2)+n/N*np.sum(pi*(1/pi-K)**2)*np.sum(lin**2)
def check():
    rng=np.random.default_rng(20261225)
    records=[];alloc=0
    for sz in [(2,2),(2,3),(1,2,3),(3,3),(2,2,3),(2,3,3),(3,5),(2,2,2,2)]:
        sizes=np.asarray(sz); n=sum(sz); N=n-1; pi=sizes/n
        g=np.stack(list(labels(sz,set(range(n)),np.empty(n,dtype=int))))
        alloc+=len(g)
        adj=[np.zeros((n,n)), np.ones((n,n))-np.eye(n),np.eye(n,k=1)+np.eye(n,k=-1)]
        for p in (.17,.41,.52,.74,.83):
            A=np.triu(1.*(rng.random((n,n))<p),1);adj.append(A+A.T)
        for A in adj:
            D=A.sum(1)
            W=(A*(g[:,:,None]==g[:,None,:])).sum(2)
            terms=(W-D*(sizes[g]-1)/N)/pi[g]
            z=(D-D.sum()/(2*N))/(n-2)
            G=A-z[:,None]-z[None,:];np.fill_diagonal(G,0)
            _,vv=np.linalg.eigh(G); u=vv[:,-1]
            for a in (np.ones(n),n*u*u-1,rng.normal(size=n)):
                empirical=terms@a
                exact=moment(A,a,sizes)
                records.append([abs(empirical.mean()),abs(empirical.var()-exact)])
                assert abs(empirical.mean())<1e-10 and abs(empirical.var()-exact)<1e-9
    print('allocation vectors (summed across sizes)',alloc)
    print('variance checks, max |mean|, max |variance difference|',len(records),np.max(records,axis=0))
    for m in (3,4,5,6):
        r=np.asarray(list(product([-1,1],repeat=2*m)))
        w=np.r_[np.full(m,-1/(m-1)),np.full(m,1/m)]
        d=r[:,0]*(r[:,2:]@w[2:]);c=r[:,2]*(r[:,3:]@w[3:])
        cov=(d*d@c)/len(c)-np.mean(d*d)*np.mean(c)
        exact=-2/(m-1)*((m-3)/(m-1)**2+1/m)
        print('sign covariance',m,cov,exact); assert abs(cov-exact)<1e-12
    print('All checks passed.')
if __name__=='__main__':check()
