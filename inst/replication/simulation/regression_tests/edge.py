"""Two-sample Setting II, EC/GEC/WEC on 15 edge-disjoint successive MSTs."""
import ctypes as ct, gzip, math, csv, sys, os, time
from pathlib import Path
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'
sys.dont_write_bytecode=True
BASE=Path(__file__).resolve().parent
SIM=BASE.parent
sys.path.insert(0,str(SIM))
from regression import sample, residuals, group_sizes, np
from multiprocessing import Pool
from functools import lru_cache
from scipy.special import ndtr
lib=ct.CDLL(str(BASE/'libedge.so')).build
lib.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*5
lib.restype=ct.c_int
@lru_cache(None)
def indices(n):
    return tuple(i.astype(np.int32) for i in np.tril_indices(n,-1))

def graph(X,n1,full=False):
    n=len(X)
    d=X@X.T
    diag=d.diagonal().copy()
    d*=-2;d+=diag[:,None];d+=diag[None,:]
    ia,ib=indices(n)
    dist=d[ia,ib]
    o=dist.argsort().astype(np.int64,copy=False)
    md=math.sqrt(dist[o[(len(o)-1)//2]])
    st=np.empty(4,np.int32)
    sel=np.zeros(len(o),np.int32) if full else None
    missing=lib(n,n1,ia.ctypes.data,ib.ctypes.data,o.ctypes.data,st.ctypes.data,sel.ctypes.data if full else None)
    if missing<0: raise ValueError('Unsupported group sizes')
    return tuple(int(x) for x in st),md,missing,sel

def moments(N,n,E,A):
    # A and B count ordered pairs of distinct edges with one or zero shared vertices.
    m=N-n
    B=E*(E-1)-A
    def meanvar(s):
        p2=s*(s-1)/(N*(N-1))
        p3=p2*(s-2)/(N-2)
        p4=p3*(s-3)/(N-3)
        mu=E*p2
        return mu,mu+A*p3+B*p4-mu*mu
    a,x=meanvar(n);b,y=meanvar(m)
    z=B*n*(n-1)*m*(m-1)/(N*(N-1)*(N-2)*(N-3))-a*b
    return a,b,x,y,z

def pvals(N,n,E,A,R1,R2):
    m=N-n
    a,b,x,y,z=moments(N,n,E,A)
    u,v=R1-a,R2-b
    ec=(u+v)/math.sqrt(x+y+2*z)
    gec=(y*u*u-2*z*u*v+x*v*v)/(x*y-z*z)
    wec=(m*u+n*v)/math.sqrt(m*m*x+n*n*y+2*m*n*z)
    return float(ndtr(-ec)),math.exp(-gec*.5),float(ndtr(-wec))


def run(d,r,X=None):
    k,n,p,c=d
    sizes=group_sizes(k,n)
    if X is None: X=residuals(*sample(d,r),sizes)
    st,_,_,_=graph(X,sizes[0])
    return pvals(n,sizes[0],*st)
