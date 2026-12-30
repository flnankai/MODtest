"""Section S.1. Run both tests from the two archived distance arrays."""
from pathlib import Path
import sys, os, csv, datetime as dt
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
import numpy as np
from scipy.special import ndtr
from scipy.spatial.distance import squareform
base=Path(__file__).resolve().parent
out=base/'output'
out.mkdir(exist_ok=True)
sys.path.insert(0,str(base.parent/'simulation'))
from mod_size import construct
from ca_mod import score
from scipy.linalg.blas import dtrmm
import json
import argparse
arg=argparse.ArgumentParser()
arg.add_argument("--draws",type=int,default=5000000)
opt=arg.parse_args()
assert opt.draws>=9999
with np.load(base/'distances.npz',allow_pickle=False) as data:
    archive=dict(data)
dates=[dt.date.fromisoformat(d) for d in archive['dates']]
day=archive['weekday']
h=archive['leverage']
p=int(archive['p'])
n=len(day)
assert (n,p)==(243,50) and len(set(dates))==n and dates==sorted(dates)
assert np.array_equal(day,[d.weekday() for d in dates])
assert np.array_equal(np.bincount(day),[48,49,50,49,47])
assert np.all((h>=0)&(h<1))
assert np.allclose(np.bincount(day,weights=h),2.)
r=archive['intercept_var_factor']
assert r.shape==(5,) and np.all((r>=0)&(r<1))
ix=np.argsort(day,kind='stable');g=day[ix]; ns=np.bincount(g);K=len(ns)
pi=ns/n
omega=-np.sqrt(np.outer(pi/(1-pi),pi/(1-pi)))
np.fill_diagonal(omega,1)
assert np.linalg.eigvalsh(omega).min()>-1e-12
def check(mode,seed,B=opt.draws):
    distances=archive[mode]
    assert len(distances)==29403 and np.all(np.isfinite(distances))
    D=squareform(distances)[np.ix_(ix,ix)]
    tau=np.median(D[np.triu_indices(n,1)])
    A=(D<=tau);np.fill_diagonal(A,False)
    assert A.sum()==2*((n*(n-1)//2+1)//2)
    mod,b,keep=construct(A,ns)
    de=A.sum(1); wi=(A&(g[:,None]==g)).sum(1)
    diff=(de-wi)/(n-ns[g])-wi/(ns[g]-1)
    v=(1+1/n)*de/(n-1)*(1-de/(n-1))*(1/(n-ns[g])+1/(ns[g]-1))
    ts=np.divide(diff,np.sqrt(v),where=v>0,out=np.zeros(n))
    assert abs(mod-max(ts**2))<1.e-10
    key=(D**2).mean(1)
    ties=np.random.default_rng(20261229).standard_normal(n)
    assert len(np.unique(key))==n
    ca,m,dec,gdec,z=score(A.astype(float),ns,key,ties)
    M,critical,gum,order,cellstarts,sz,bb,u=score(A.astype(float),ns,key,ties,detail=True)
    assert abs(ca-max(M**2))<1e-9 and np.allclose(bb,b)
    pca=-np.expm1(m*np.log1p(-2*ndtr(-np.sqrt(ca))))
    assert (pca<.05)==dec
    Gamma=(b@b.T)*omega[g[:,None],g]
    G=Gamma[np.ix_(keep,keep)]
    assert np.allclose(np.diag(G),1)
    L=np.asfortranarray(np.linalg.cholesky(G))
    rng=np.random.default_rng(seed)
    maxima=[]
    for i in range(0,B,4000):
        x0=rng.standard_normal((min(4000,B-i),len(L)))
        Z=dtrmm(1.,L,x0.T,lower=1,overwrite_b=1)
        maxima.append((Z*Z).max(axis=0))
    maxima=np.hstack(maxima)
    pm=float((maxima>=mod).mean());se=(pm*(1-pm)/B)**.5
    ret=np.array([np.quantile(abs(diff[g==k]),[.25,.5,.75]) for k in range(K)])
    with open(out/(mode+'_days.csv'),'w',encoding='utf-8-sig',newline='') as f:
        writer=csv.writer(f);writer.writerow(['date','weekday','leverage','degree','within_count','within_proportion','between_proportion','abs_difference','MOD_score'])
        for i in ix.argsort():
            j=ix[i]
            writer.writerow([dates[j],int(day[j]+1),h[j] if mode=='adjusted' else '',de[i],wi[i],wi[i]/(ns[g[i]]-1),(de[i]-wi[i])/(n-ns[g[i]]),abs(diff[i]),ts[i]])
    cor=float(archive[mode+'_corr'])
    result=dict(n=n,p=p,ns=ns.tolist(),mode=mode,seed=seed,B=B,tau=tau,nonconstant=int(keep.sum()),
                isolated=int(sum(de==0)),universal=int(sum(de==n-1)),maxdate=dates[ix[np.argmax(ts**2)]].isoformat(),
                MOD=float(mod),mod_p=pm,mod_se=se,mod_critical=float(np.quantile(maxima,.95,method='inverted_cdf')),
                mod_p9999=float((maxima[:9999]>=mod).mean()),mod_crit9999=float(np.quantile(maxima[:9999],.95,method='inverted_cdf')),
                CA=float(ca),ca_p=float(pca),ca_critical=float(critical),ca_m=m,ca_maxrow=int(np.argmax(M*M)+1),median=ret[:,1].tolist(),
                scale_corr=cor,maxleverage=float(h.max()) if mode=='adjusted' else None,
                intercept_variance_factor=r.tolist() if mode=='adjusted' else None,ratio=p*np.log(n)/n)
    print(result,flush=True)
    (out/(mode+'.json')).write_text(json.dumps(result,indent=2))
if __name__=='__main__':
    check('raw',2026122901)
    check('adjusted',2026122902)
