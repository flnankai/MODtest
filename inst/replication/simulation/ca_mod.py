"""Linear CA-MOD for the non-regression experiments."""
from mod_size import np,Path,Pool,MAIN,SMALL,GRIDS,group_sizes,monotonic,csv,sys,os
from mod_power import GRID,TABLE,MIX,CURVE,generate
from scipy.special import ndtri
from scipy.sparse.linalg import eigsh,ArpackNoConvergence
import math,ctypes
from numpy.ctypeslib import ndpointer
lib=Path(__file__).with_name('helmert.so')
fast=None
if lib.exists() and os.getenv('CA_PYTHON')!='1':
    fast=ctypes.CDLL(str(lib.resolve())).norms
    ll=ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
    db=ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fast.argtypes=[ctypes.c_int,ctypes.c_int,ll,ll,db,db,db];fast.restype=None

def factor(ns):
    n=ns.sum(); pi=ns/n
    a=ns*(ns-1)
    b=a*(ns-2)
    e2=(a/pi**2).sum()/(n*(n-1))
    e3=(b/pi**2).sum()/(n*(n-1)*(n-2))
    e4=((b*(ns-3)/pi**2).sum()+(a/pi).sum()**2-((a/pi)**2).sum())/(n*(n-1)*(n-2)*(n-3))
    return e2-2*e3+e4

def norms(B,o,a,sz,j,use_c):
    n=len(B)
    if fast is not None and use_c:
        out=np.empty(n)
        fast(n,len(a),o,np.r_[a,n],B,B.mean(axis=0),out)
        return np.sqrt(out)
    H=B[o]-B.mean(axis=0)
    s=H.cumsum(0);prev=np.vstack([np.zeros((1,n)),s])
    H=((j+1)[:,None]*H-(s-np.repeat(prev[a],sz,axis=0)))/np.sqrt(np.maximum(1,j*(j+1)))[:,None]
    H[a]=(prev[a+sz]-prev[a])/np.sqrt(sz)[:,None]
    return np.linalg.norm(H,axis=1)
def leading_unit(G,key,ties,archive=False):
    """Top eigenspace projection. archive=True replays the original numerical solver."""
    n=len(G)
    if archive:
        if np.max(abs(G))==0:
            return ties/np.linalg.norm(ties)
        try:
            return eigsh(G,k=1,which='LA',v0=key,tol=1.e-6)[1][:,0]
        except ArpackNoConvergence:
            w0,V=np.linalg.eigh(G)
            V=V[:,np.isclose(w0,w0[-1],atol=1.e-10,rtol=1.e-11)]
            u=V@(V.T@ties)
            return u/np.linalg.norm(u)
    from scipy.linalg import eigh
    # Computing the top two eigenvalues also detects ties when the starting
    # vector of an iterative eigensolver misses a leading eigendirection.
    tol=64*n*np.finfo(float).eps
    lam,U=eigh(G,subset_by_index=(n-2,n-1),check_finite=False)
    atol=tol*max(1.,np.linalg.norm(G,ord=np.inf))
    if lam[-1]-lam[-2]>atol:
        return U[:,-1]
    if np.max(np.abs(G))<=tol:
        U=np.eye(n)
    else:
        ev,U=eigh(G,check_finite=False)
        U=U[:,ev>=ev[-1]-atol]
    for x in (key,ties):
        u=U@(U.T@x)
        length=np.linalg.norm(u)
        if length>tol*np.linalg.norm(x):
            return u/length
    raise ArithmeticError("No nonzero projection. Supply fresh independent normal tie breakers.")


def aggregate_score(A,h,d,f,w,pi,vb,vlin):
    """Use a scale-free variance check with a direct residual if subtraction cancels."""
    n=len(A); N=n-1
    scale=np.max(np.abs(h))
    if scale==0:return 0.
    h=h/scale
    dd=.5*(h*d+A@h)
    z1=(dd-.5*dd.sum()/N)/(n-2)
    lin=2*z1-h*d/N
    total=h@dd
    norm2=total-2*(z1@dd)
    tol=64*n*np.finfo(float).eps
    # Edge weights can cancel in total itself when h has opposite signs.
    if norm2<=tol*max(1.,total,d@(h*h)):
        H=.5*(h[:,None]+h[None,:])*A-z1[:,None]-z1[None,:]
        np.fill_diagonal(H,0.)
        norm2=np.sum(H*H)
        if norm2<=tol**2*max(1.,total):norm2=0.
    linear=lin@lin
    if linear<=tol**2*(h@h):linear=0.
    var=2*vb*norm2+vlin*linear
    return np.sum(h*((w-d*f)/pi))/np.sqrt(var) if var>0 else 0.


def score(A,sizes,key,ties,alpha=.05,use_c=True,detail=False,archive=None):
    """A hollow symmetric 0/1 float array. Groups contiguous. Key is pooled mean squared distance."""
    n=len(A);K=len(sizes);N=n-1;L=math.log(n)
    ns=np.array(sizes);g=np.repeat(np.arange(K),ns);pks=ns/n
    m=ns[g];pi=m/n;f=(m-1)/N
    d=A.sum(axis=1);q=d/N
    sd=np.sqrt(N*q*(1-q))
    w=np.add.reduceat(A,np.r_[0,ns.cumsum()[:-1]],axis=1)[np.arange(n),g]
    z=np.divide(d*f-w,sd*np.sqrt(pi*(1-pi)),out=np.zeros(n),where=sd>0)
    B=np.ascontiguousarray(A-q[:,None]);np.fill_diagonal(B,0)
    B/=np.where(sd>0,sd,1.)[:,None]
    pos=np.lexsort((ties,key,d));bid=pos.argsort()//math.ceil(K*L)*K+g
    o=np.lexsort((ties,key,d,bid))
    a=np.r_[0,np.flatnonzero(np.diff(bid[o]))+1];sz=np.diff(np.r_[a,n])
    j=np.arange(n)-np.repeat(a,sz)
    dn=norms(B,o,a,sz,j,use_c)
    floor=np.sqrt(j/(j+1.))/np.sqrt(L);floor[a]=.5*np.sqrt(sz/L)
    y=(z-(np.bincount(g,z)/ns)[g])[o]
    prev=np.r_[0.,y.cumsum()]
    H=((j+1)*y-(prev[1:]-np.repeat(prev[a],sz)))/np.sqrt(np.maximum(1,j*(j+1)))
    H[a]=(prev[a+sz]-prev[a])/np.sqrt(sz)
    M=H/np.maximum(dn,floor)
    adj=(d-.5*d.sum()/N)/(n-2)
    G=A-adj[:,None];G-=adj[None,:];np.fill_diagonal(G,0)
    vb=factor(ns);vlin=n/N*np.sum(pks*(1/pks-K)**2)
    if archive is None:archive=os.getenv('CA_ARCHIVE')=='1'
    def global_row(h):
        if not archive:
            return aggregate_score(A,h,d,f,w,pi,vb,vlin)
        dd=.5*(h*d+A@h)
        z1=(dd-.5*dd.sum()/N)/(n-2)
        lin=2*z1-h*d/N
        norm2=max(0.,h@dd-2*(z1@dd))
        var=2*vb*norm2+vlin*(lin@lin)
        return np.sum(h*((w-d*f)/pi))/np.sqrt(var) if var>1.e-14 else 0.
    if archive and (np.all(d==0) or np.all(d==N)):
        u=ties/np.linalg.norm(ties)
    else:
        u=leading_unit(G,key,ties,archive=archive)
    h2=n*u*u-1.
    if not archive and np.max(np.abs(h2))<=64*n*np.finfo(float).eps:
        h2=np.zeros(n)
    M[a[0]]=global_row(np.ones(n))
    M[a[1]]=global_row(h2)
    stat=float(np.max(M*M))
    m=n-len(a)
    crit=(-ndtri(-.5*np.expm1(np.log1p(-alpha)/max(m,1))))**2
    gum=2*L-np.log(L)-np.log(np.pi)-2*np.log(-np.log1p(-alpha))
    if detail:return M,crit,gum,o,a,sz,B,u
    return stat,m,int(stat>crit),int(stat>gum),np.count_nonzero(sd==0)

NULL=[(*k,0,0) for k in MAIN+SMALL]
ALL=NULL+TABLE+MIX+CURVE
def grid(des):
    return (0,1,2) if (des in TABLE or (des[3]==0 and des[:3] in MAIN)) else (0,)
def samples(des,lo,hi):
    K,n,p,c,code=des
    if c==0:
        rng=np.random.default_rng([26122410,K,n,p])
        for _ in range(lo):rng.standard_normal((n,p))
    ix=np.tril_indices(n,-1);qs=grid(des)
    rank=[math.ceil(len(ix[0])*GRIDS[j])-1 for j in qs]
    for r in range(lo,hi):
        X=generate(des,r) if c else rng.standard_normal((n,p))
        D=X@X.T;v=D.diagonal().copy();D*=-2;D+=v[:,None];D+=v[None,:]
        key=D.mean(1);ties=np.random.default_rng([26122497,*des,r]).standard_normal(n)
        dd=D[ix];dd.partition(rank)
        for j,idx in zip(qs,rank):
            A=np.tril(D<=dd[idx],-1);A|=A.T
            yield r,j,A.astype(float),key,ties
def job(t):
    des,lo,hi,dest=t
    file=Path(dest)/('_'.join(map(str,des))+f'_{lo:04d}_{hi:04d}.csv')
    if not file.exists():
        sizes=group_sizes(*des[:2])
        rows=[(*des,j,r,*score(A,sizes,key,ties)) for r,j,A,key,ties in samples(des,lo,hi)]
        with file.with_suffix('.tmp').open('w',newline='') as f:csv.writer(f).writerows(rows)
        file.with_suffix('.tmp').replace(file)
    return (hi-lo)*len(grid(des))
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'all'
    out='ca_runs' if mode=='all' else 'ca_smoke';Path(out).mkdir(exist_ok=True)
    start=monotonic();total=0
    workers=int(sys.argv[2]) if len(sys.argv)>2 else 8
    count=1000 if mode=='all' else 2
    jobs=[(d,i,min(i+100,count),out) for i in range(0,count,100) for d in sorted(ALL,key=lambda d:-d[1]**2*len(grid(d)))]
    with Pool(workers) as pool:
        for j,done in enumerate(pool.imap_unordered(job,jobs)):
            total+=done
            if j%10==9 or j==len(jobs)-1:print(total,round(monotonic()-start,2),flush=True)
