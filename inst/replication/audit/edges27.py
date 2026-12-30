"""Numerical boundary and finite enumeration tests. Run with python3 -B audit/edges27.py."""
import sys, itertools, math, os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'simulation'))
from mod_size import np,construct,gaussian_factor,simulate
from ca_mod import score
from regression import residuals,one
import regression
rng=np.random.default_rng(271203)
def evaluate(A,sizes,key,ties):
    y,_,_,_,a,_,_,u=score(A,sizes,key,ties,use_c=False,detail=True,archive=False)
    return y[a[:2]],u
x=np.array([0.,-1.,7.,1.])
D=(x[:,None]-x)**2
A=(D<=1.).astype(float)
np.fill_diagonal(A,0)
z,u=evaluate(A,[2,2],D.mean(axis=1),np.arange(4))
assert np.allclose(4*u*u-1,45/53*np.array([1,-1,1,-1]),rtol=0,atol=1e-13)
assert z[1]==0
print('4-point zero variance score',z[1])
def labels(sizes):
    def assign(left,spare):
        if len(left)==1:
            yield [spare]
        else:
            for group in itertools.combinations(spare,left[0]):
                for rest in assign(left[1:],tuple(sorted(set(spare)-set(group)))):
                    yield [group]+rest
    l=[]
    for a in assign(sizes,tuple(range(sum(sizes)))):
        j=np.empty(sum(sizes),int)
        for i,g in enumerate(a):j[list(g)]=i
        l.append(j)
    assert np.all(l[0]==np.repeat(np.arange(len(sizes)),sizes))
    return np.array(l)
ng=0;nscores=0;zero=0;worst=0.;alloc=0
for sizes in ([2,2],[2,3],[2,4],[2,2,2],[2,2,3]):
    n=sum(sizes);ii,jj=np.triu_indices(n,1);N=len(ii)
    js=labels(sizes)
    pi=np.array(sizes)[js]/n
    f=(np.array(sizes)[js]-1)/(n-1)
    linear=((js[:,:,None]==js[:,None,:])-f[:,:,None])/pi[:,:,None]
    codes=range(1<<N) if n<=5 else [0,2**N-1,*rng.integers(1,2**N-1,1000)]
    for code in codes:
        A=np.zeros((n,n))
        A[ii,jj]=(code>>np.arange(N))&1;A=A+A.T
        key=rng.random(n)
        z,u=evaluate(A,sizes,key,rng.normal(size=n))
        weights=np.array([np.ones(n),n*u*u-1.])
        if np.max(abs(weights[1]))<64*n*np.finfo(float).eps:weights[1]=0.
        vals=np.einsum('ijk,jk->ij',linear,A)@weights.T
        assert abs(vals.mean(axis=0)).max()<1.e-11
        sd=vals.std(axis=0)
        ref=np.divide(vals[0],sd,out=np.zeros(2),where=sd>1e-10)
        err=np.max(abs(z-ref))
        assert err<=1e-8,(sizes,code,z,ref,sd)
        worst=max(worst,err);nscores+=2;ng+=1;zero+=int((sd<=1.e-10).sum());alloc+=len(js)
print(f'Graphs {ng}, label assignments {alloc}, scores {nscores}, zero variance {zero}, max discrepancy {worst:.3g}')
for sizes in ([2,4],[2]*6):
    n=sum(sizes)
    for w in (0,1):
        A=w*(1-np.eye(n))
        t,b,keep=construct(A,sizes)
        assert t==0 and not keep.any()
        fac,tri=gaussian_factor(b,keep,sizes)
        assert simulate(fac,tri,t,3)[0]==0
        assert score(A,sizes,np.zeros(n),rng.normal(size=n),archive=False)[0]==0
print('MOD and CA-MOD: 4 empty or complete graphs, all zero')
E=rng.normal(size=(8,5))
special=[np.ones((4,2)),np.array([[1,0],[0,1],[0,1],[0,0]],float)]
for mat in special:
    W=np.vstack((rng.normal(size=(4,2)),mat))
    assert not residuals(W,E,[4,4]).any()
    saved=regression.sample
    try:
        regression.sample=lambda d,r:(W,E)
        rec=one((2,8,5,0),0,[4,4],np.tril_indices(8,-1))
        regression.check(rec)
        assert rec[5]==rec[6]==rec[13]==0
    finally:regression.sample=saved
# All distances tied at a positive value across two different centers.
W=np.vstack([rng.normal(size=(4,2)) for i in range(2)])
X=np.tile(np.array([0.,1.]),4)[:,None]
old=regression.residuals
try:
    regression.residuals=lambda *args:X
    rec=one((2,8,1,0),0,[4,4],np.tril_indices(8,-1))
    regression.check(rec)
    assert rec[5]==1. and rec[7]==8
finally:regression.residuals=old
ntrial=0;mx=0.
for n1,n2 in [(8,12),(50,100),(100,200)]:
    for i in range(30):
        W=rng.normal(size=(n1+n2,2));E=rng.normal(size=(n1+n2,6))
        ans=residuals(W,E,[n1,n2])
        for s in (slice(n1),slice(n1,None)):
            q=np.linalg.qr(W[s])[0];P=np.eye(len(q))-q@q.T
            ref=(P@E[s])/np.sqrt(P.diagonal()[:,None])
            mx=max(mx,np.max(abs(ans[s]-ref)))
        ntrial+=1
assert mx<1.e-10
print(f'OLS: rank loss, unit leverage, tied median and {ntrial} full-rank trials, max QR discrepancy {mx:.3g}')
W=np.array([[1.,0.],[0.,1.],[1e-8,1.]]*2)
E=rng.normal(size=(6,4))
v=np.array([-1e-8,-1.,1.])
v=v/np.linalg.norm(v)
ref=np.vstack([np.outer(np.sign(v),v@e) for e in np.split(E,2)])
err=np.max(abs(residuals(W,E,[3,3])-ref))
assert err<1e-12
print(f'Near-unit leverage, analytic rank-one projection discrepancy {err:.3g}')
