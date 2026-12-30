"""Gamma-calibrated MOD power. Run this file in the simulation directory."""
from mod_size import (np, csv, Path, GRIDS, MAIN, group_sizes, construct,
                      gaussian_factor, simulate, dtrmm, B, R, Pool, monotonic)
import os, sys
from scipy.special import ndtr, ndtri
from math import sqrt, ceil
GRID = {1:[0,1,1.8,2.2,2.6], 2:[0,.5,1,1.5,2], 3:[float("inf"),100,60,30,15]}
PARS = {2:{1:2.,2:.8,3:45,4:.05}, 6:{1:2.6,2:1.,3:30}}
# A design is (number of groups, n, p, alternative, parameter in thousandths).
def design(K,n,p,c,a=None):
    return K,n,p,c,round(1000*(PARS[K][c] if a is None else a))
TABLE = [design(*z,c) for z in MAIN for c in (1,2,3)]
MIX = [design(*z,4) for z in MAIN if z[0]==2]
CURVE = [design(6,300,50,c,a) for c,x in GRID.items() for a in x[1:] if a!=PARS[6][c]]
ALL = TABLE + MIX + CURVE
def js(d):
    return (0,1,2) if d in TABLE else (0,)
def generate(d,r):
    K,n,p,c,code=d
    a=code/1000
    # Quantiles share X. Curve strengths within a case share the base N(0,1) array.
    rng=np.random.default_rng([26122421,K,n,p,c,r])
    X=rng.standard_normal((n,p))
    Y=X[(n//3 if K==2 else n//2):]
    m=len(Y)
    if c==1:
        Y+=a/sqrt(p)
    elif c==2:
        Y+=sqrt(a/sqrt(p))*rng.standard_normal((m,1))
    elif c==3:
        Y*=np.sqrt((a-2)/rng.chisquare(a,(m,1)))
    elif c==4:
        mask=rng.random(m)<a
        Y[mask]=20+sqrt(3)*Y[mask]
    else:raise ValueError(c)
    return X
def graphs(X,ix,qs):
    D=X@X.T
    v=D.diagonal().copy()
    D*=-2; D+=v[:,None]; D+=v[None,:]
    e=D[ix]
    rank=[ceil(len(e)*GRIDS[j])-1 for j in qs]
    e.partition(rank)
    for j,k in zip(qs,rank):
        A=np.tril(D<=e[k],-1)
        A |= A.T
        yield j,A
def gauss_seed(d,j,r):
    return [26122485,*d,j,r]

def decide(t2,b,keep,sizes,seed):
    """Exact simulation of the same 9999-draw order-statistic test.
    An optional binomial construction simulates the exceedance count in the
    upper tail. See README. No probability approximation or early futility rule.
    """
    t=sqrt(t2)
    m=int(keep.sum())
    if not m:return (0,'constant',0,B,0)
    p1=2*ndtr(-t)
    cap=m*p1
    if cap>.14:
        F,tri=gaussian_factor(b,keep,sizes)
        reject,used,hits=simulate(F,tri,t2,seed)
        return reject,'direct',used,hits,0
    # Obtain Bernoulli(P(max |Z|>=t)) exactly by thinning union-bound proposals.
    rng=np.random.default_rng(seed)
    M=rng.binomial(B,cap)
    need=(B+1)//20
    if M<need:
        return 1,'bound',0,-1,M
    F,tri=gaussian_factor(b,keep,sizes)
    if len(sizes)==2:F=F[keep]
    if tri:
        G=np.tril(F)
        cov=G@G.T
    else:cov=F@F.T
    hits=0
    for start in range(0,M,256):
        a=min(256,M-start)
        idx=rng.integers(m,size=a)
        E=rng.standard_normal((a,F.shape[1]))
        Z=dtrmm(1.,F,E.T,lower=1,overwrite_b=1).T if tri else E@F.T
        # Conditional draws given Z_i >= t suffice by symmetry of the absolute maximum.
        tail=-ndtri((1-rng.random(a))*(p1/2))
        Z+=cov[idx,:]*(tail-Z[np.arange(a),idx])[:,None]
        Z[np.arange(a),idx]=tail
        np.abs(Z,out=Z)
        mult=np.count_nonzero(Z>=t,axis=1)
        mult=np.maximum(mult,1)
        hits+=np.count_nonzero(rng.random(a)*mult<1)
        if hits>=need:break
    return int(hits<need),'thinned',start+a,hits,M

def run(job):
    d,lo,hi,out=job
    K,n,p,c,code=d
    path=Path(out)/('_'.join(map(str,d))+f'_{lo:04d}_{hi:04d}.csv')
    if path.exists():return None
    sizes=group_sizes(K,n)
    ix=np.tril_indices(n,-1)
    records=[]
    for r in range(lo,hi):
        X=generate(d,r)
        for j,A in graphs(X,ix,js(d)):
            t2,b,keep=construct(A,sizes)
            rec=decide(t2,b,keep,sizes,gauss_seed(d,j,r))
            records.append((*d,j,r,t2,n-int(keep.sum()),*rec))
    with path.with_suffix('.tmp').open('w',newline='') as h:csv.writer(h).writerows(records)
    path.with_suffix('.tmp').replace(path)
    return path.name,len(records),sum(row[9] for row in records)
if __name__=='__main__':
    # Examples: python mod_power.py all 8
    #           python mod_power.py test 2
    mode=sys.argv[1] if len(sys.argv)>1 else "all"
    workers=int(sys.argv[2]) if len(sys.argv)>2 else min(9,os.cpu_count() or 1)
    out=sys.argv[3] if len(sys.argv)>3 else ('smoke_power' if mode=='test' else 'runs_power')
    Path(out).mkdir(exist_ok=True,parents=True)
    ds={'all':ALL,'tables':TABLE,'figure':CURVE,'mix':MIX,'test':[TABLE[0],TABLE[-1],TABLE[-4],CURVE[4],MIX[0]]}[mode]
    start=monotonic()
    nj=100 if mode!='test' else 4
    jobs=[(d,lo,lo+nj,out) for lo in range(0,R if mode!='test' else nj,nj)
          for d in sorted(ds,key=lambda d:-d[1]**2*len(js(d)))]
    with Pool(workers) as pool:
        for rec in pool.imap_unordered(run,jobs):
            if rec:print(round(monotonic()-start,2),*rec,flush=True)

