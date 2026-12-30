"""Check reference CA-MOD scores at the nearest cutoffs and across designs.
Run from the simulation directory. Optionally pass the number of workers.
"""
import csv, gzip, math, sys
from pathlib import Path
from multiprocessing import Pool
from collections import defaultdict
import ca_mod as ca
from ca_mod import np
from scipy.special import ndtri
from scipy.spatial.distance import squareform
import regression as reg
ROOT=Path(__file__).resolve().parent

def verify_ties():
    # C8 has a two-dimensional leading eigenspace after centering.
    n=8
    A=np.roll(np.eye(n),1,0); A=A+A.T
    G=A-2/(n-1)
    np.fill_diagonal(G,0)
    t=np.arange(n)*(2*np.pi/n)
    ties=np.cos(t)+.25*np.sin(t)
    for key,v in ((3+np.sin(t),np.sin(t)),(np.ones(n),ties)):
        u=ca.leading_unit(G,key,ties)
        assert abs(abs(u@v)/np.linalg.norm(v)-1)<1.e-10
        r=ca.score(A,[3,5],key,ties,detail=True,archive=False)
        assert abs(abs(r[-1]@v)/np.linalg.norm(v)-1)<1.e-10
    key=2+np.sin(t)
    for A in (np.zeros((n,n)),np.ones((n,n))-np.eye(n)):
        z=ca.score(A,[3,5],key,ties,detail=True,archive=False)
        assert np.max(np.abs(z[0]))==0
        assert abs(abs(z[-1]@key)/np.linalg.norm(key)-1)<1.e-10
    print('Verified both projections on a cycle and zero scores on empty and complete graphs.',flush=True)

def gather():
    jobs=defaultdict(dict)
    counters=defaultdict(int)
    for name,kind in [('CA_trials_v9.csv.gz','direct'),('setting_ii_trials.csv.gz','regression')]:
        with gzip.open(ROOT/name,'rt') as f:
            rows=csv.reader(f);next(rows)
            for a in rows:
                d=tuple(map(int,a[:4]));k,n,_,_=d
                if kind=='direct':
                    d+=round(float(a[4])*1000),
                    j=ca.GRIDS.index(float(a[5])); r=int(a[6]); i=7
                else:
                    j=0;r=int(a[4]); i=13
                counters[kind+'_archive']+=1
                if a[i]:
                    stat=float(a[i]);m=int(a[i+1])
                    finite=(ndtri(-.5*math.expm1(math.log1p(-.05)/m)))**2
                    gum=2*math.log(n)-math.log(math.log(n))-math.log(math.pi)-2*math.log(-math.log(.95))
                    close=min(abs(stat-finite),abs(stat-gum))<=.01
                    assert (int(stat>finite),int(stat>gum))==tuple(map(int,a[i+2:i+4]))
                    counters[kind+'_both_cutoffs_checked']+=1
                else:
                    stat=None;close=False
                if r not in (0,1000) and not close:continue
                counters[kind+'_near']+=int(close)
                counters[kind+'_first']+=int(r in (0,1000))
                jobs[kind,d][r,j]=(stat,*map(int,a[i+2:i+4]))
    print(dict(counters),flush=True)
    return [(kind,d,dct) for (kind,d),dct in jobs.items()]

def check_one(task):
    kind,d,indices=task
    k,n,p,c=d[:4];sz=ca.group_sizes(k,n)
    matched=0;diff=0
    def verify(r,j,A,key,ties):
        nonlocal matched,diff
        if (r,j) not in indices:return
        old,of,og=indices[r,j]
        x,m,f,g,z=ca.score(A,sz,key,ties,archive=False)
        if (f,g)!=(of,og):
            raise ArithmeticError(('Rejection change',kind,d,r,j,x,old,f,g,of,og))
        if old is not None:diff=max(diff,abs(x-old))
        matched+=1
    if kind=='direct':
        # Reuse the simulation's pooled order statistics. Advance each
        # Gaussian stream once for all selected replications in that design.
        if c:
            for r in sorted(set(r for r,j in indices)):
                for args in ca.samples(d,r,r+1):verify(*args)
        else:
            rng=np.random.default_rng([26122410,k,n,p])
            indices0=np.tril_indices(n,-1);wanted=set(r for r,j in indices)
            for r in range(max(wanted)+1):
                X=rng.standard_normal((n,p))
                if r not in wanted:continue
                D=X@X.T;v=D.diagonal().copy();D*=-2;D+=v[:,None];D+=v[None,:]
                key=D.mean(1)
                ties=np.random.default_rng([26122497,*d,r]).standard_normal(n)
                q=D[indices0]
                for j in ca.grid(d):
                    if (r,j) not in indices:continue
                    rank=math.ceil(len(q)*ca.GRIDS[j])-1
                    q.partition(rank)
                    A=np.tril(D<=q[rank],-1);A|=A.T
                    verify(r,j,A.astype(float),key,ties)
    else:
        for r,j in indices:
            X=reg.residuals(*reg.sample(d,r),sz)
            D=X@X.T;v=D.diagonal().copy();D*=-2;D+=v[:,None];D+=v[None,:]
            tmp=D[np.tril_indices(n,-1)];rank=(len(tmp)-1)//2;tmp.partition(rank)
            A=np.tril(D<=tmp[rank],-1);A|=A.T
            ties=np.random.default_rng([261224053,*d,r]).standard_normal(n)
            verify(r,j,A.astype(float),D.mean(1),ties)
    assert matched==len(indices)
    return kind,matched,diff

def empirical():
    loc=ROOT.parent/'empirical'
    if not (loc/'distances.npz').exists():return
    import json
    with np.load(loc/'distances.npz') as ar:
        day=ar['weekday'];sizes=np.bincount(day); ix=np.argsort(day,kind='stable')
        for mode in ['raw','adjusted']:
            D=squareform(ar[mode])[np.ix_(ix,ix)]
            A=(D<=np.median(ar[mode])).astype(float);np.fill_diagonal(A,0)
            key=(D**2).mean(1);ties=np.random.default_rng(20261229).standard_normal(len(day))
            v=json.loads((loc/'output'/(mode+'.json')).read_text())
            z,m,f,g,_=ca.score(A,sizes,key,ties,archive=False)
            M,_,_,_,a,_,_,_=ca.score(A,sizes,key,ties,archive=False,detail=True)
            assert abs(z-v['CA'])<1.e-9 and m==v['ca_m']
            print('SSE 50',mode,'maximum square',z,'aggregate squares',(M[a[:2]]**2).tolist(),flush=True)

if __name__=='__main__':
    verify_ties()
    empirical()
    jobs=gather()
    results=defaultdict(list)
    with Pool(int(sys.argv[1]) if len(sys.argv)>1 else 2) as pool:
        for kind,num,err in pool.imap_unordered(check_one,sorted(jobs,key=lambda xx:-len(xx[2])*xx[1][1]**3)):
            results[kind].append((num,err))
    for k in sorted(results):
        print(k, 'replayed',sum(v[0] for v in results[k]),'decision changes',0,'maximum statistic error',max(v[1] for v in results[k]))
