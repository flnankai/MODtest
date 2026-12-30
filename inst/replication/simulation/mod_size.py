"""MOD size with fixed group Gaussian maxima. Requires only NumPy and SciPy."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from scipy.linalg.blas import dtrmm,dsyrk
from scipy.linalg.lapack import dpotrf
from multiprocessing import Pool
from pathlib import Path
from time import monotonic
import sys,csv
MAIN=[(K,n,p) for K,n in [(2,150),(2,300),(6,300),(6,600)] for p in [50,100,200,500]]
SMALL=[(2,n,p) for n in (150,300) for p in (2,5,10)]
GRIDS=[.5,.25,.75]
R=1000
B=9999
B_SEED=26122473
def group_sizes(K,n):
    return [n//3,2*n//3] if K==2 else [n//K]*K
def get_graph(X,ix,j):
    D=X@X.T
    v=D.diagonal().copy()
    D*=-2;D+=v[:,None];D+=v[None,:]
    e=D[ix]
    # Generalized inverse of the empirical distance cdf, Eq. in Section 2.2.
    # For a continuous Gaussian sample, the edge count is ceil(xi*n*(n-1)/2).
    idx=int(np.ceil(len(e)*GRIDS[j]))-1
    e.partition(idx)
    A=np.tril(D<=e[idx],-1)
    A |= A.T
    assert A.sum()>=2*(idx+1)  # ties included
    return A
def construct(A,sizes):
    n=len(A);d=A.sum(axis=1);q=d/(n-1)
    keep=(d>0)&(d<n-1)
    a=np.empty(n);w=np.empty(n);start=0
    for m in sizes:
        s=slice(start,start+m)
        w[s]=A[s,s].sum(axis=1)
        a[s]=m
        start+=m
    u=q*(1-q)
    delta=(d-w)/(n-a)-w/(a-1)
    var=(1/(n-a)+1/(a-1))*(1+1/n)*u
    T2=np.divide(delta**2,var,out=np.zeros(n),where=keep)
    b=A-q[:,None]
    np.fill_diagonal(b,0.)
    b/=np.sqrt((n-1)*np.where(keep,u,1))[:,None]
    return T2.max(),b,keep
def gaussian_factor(b,keep,sizes):
    # For K=2, Omega has off-diagonal -1, the signed rows give the exact factor.
    if len(sizes)==2:
        b=b.copy()
        b[sizes[0]:]*=-1
        return b,False
    assert len(sizes)==6 and len(set(sizes))==1
    # Compute the lower triangle of Gamma, dropping zero rows.
    if not keep.all():b=b[keep]
    if len(b)==0:return np.zeros((1,len(sizes))),False
    S=dsyrk(1.,b.T,trans=1,lower=1)
    start=0
    for cnt in keep.reshape(6,-1).sum(1):
        S[start:start+cnt,:start]*=-1./5.
        start+=cnt
    assert start==len(b)
    F,info=dpotrf(S,lower=1,clean=0,overwrite_a=1)
    if info:
        g=np.repeat(np.arange(len(sizes)),sizes)[keep]
        V=(b@b.T)*np.where(g[:,None]==g,1.,-1./5.)
        e,Q=np.linalg.eigh(V)
        assert min(e)>-1.e-9
        return Q*np.sqrt(np.maximum(e,0.)),False
    return F,True
def simulate(factor,triangular,T2,seed,B=B,check=False):
    # T2 above the empirical 95th percentile iff <500 of 9999 maxima reach T2.
    # Early non-rejection after the 500th exceedance does not change this decision.
    gen=np.random.default_rng(seed)
    t=np.sqrt(T2);r=0;ex=0;cut=(B+1)//20
    assert (B+1)%20==0
    while r<B:
        num=min(256,B-r)
        X=gen.standard_normal((num,factor.shape[1]))
        if triangular:
            Y=dtrmm(1.,factor,X.T,lower=1,overwrite_b=1).T
        else:
            Y=X@factor.T
        np.abs(Y,out=Y)
        ex+=np.count_nonzero(Y.max(axis=1)>=t);r+=num
        if ex>=cut and not check:break
    return int(ex<cut),r,ex
def job(args):
    K,n,p,j,lo,hi,out=args
    file=Path(out)/f'{K}_{n}_{p}_{j}_{lo:04}_{hi:04}.csv'
    if file.exists(): return
    rng=np.random.default_rng([26122410,K,n,p])
    for _ in range(lo):rng.standard_normal((n,p))
    ix=np.tril_indices(n,-1);sizes=group_sizes(K,n)
    records=[]
    for r in range(lo,hi):
        X=rng.standard_normal((n,p))
        A=get_graph(X,ix,j)
        T,b,keep=construct(A,sizes)
        F,tri=gaussian_factor(b,keep,sizes)
        reject,normals,hits=simulate(F,tri,T,[B_SEED,K,n,p,j,r])
        records.append((K,n,p,j,r,T,keep.sum(),int(tri),reject,normals,hits))
    with file.with_suffix('.tmp').open('w') as h:csv.writer(h).writerows(records)
    file.with_suffix('.tmp').replace(file)
    return str(file),sum(u[8] for u in records)
if __name__=='__main__':
    # Usage: python mod_size.py main|small|quartiles|all [workers] [output]
    batch=sys.argv[1] if len(sys.argv)>1 else 'all'
    threads=int(sys.argv[2]) if len(sys.argv)>2 else min(8,os.cpu_count() or 1)
    out=sys.argv[3] if len(sys.argv)>3 else ("smoke" if batch=="test" else "runs")
    Path(out).mkdir(exist_ok=True,parents=True)
    start=monotonic()
    settings=[]
    if batch in ['main','all']:settings+=[(*u,0) for u in MAIN]
    if batch in ['small','all']:settings+=[(*u,0) for u in SMALL]
    if batch in ['quartiles','all']:settings+=[(*u,j) for j in (1,2) for u in MAIN]
    jobs=[(*s,lo,lo+250,out) for lo in range(0,R,250) for s in sorted(settings,key=lambda z:-z[1])]
    if batch=='test':jobs=[(*s,0,10,out) for s in [(6,600,500,0),(6,300,100,0),(2,300,200,0),(2,150,2,0)]]
    if not jobs:raise ValueError("Specify main, small, quartiles, all or test.")
    with Pool(threads) as pool:
        for item in pool.imap_unordered(job,jobs):
            if item:print(round(monotonic()-start,2),item,flush=True)
