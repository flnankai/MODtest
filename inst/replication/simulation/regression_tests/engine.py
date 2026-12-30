import os,sys,ctypes,time,csv
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import regression as reg
import numpy as np
from scipy.special import gammaincc
from itertools import combinations
from functools import lru_cache
def link(f):
    s=ctypes.CDLL(str(here/f)).perfect
    s.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_double,ctypes.c_void_p,ctypes.c_void_p]
    s.restype=ctypes.c_int
    return s
s=link('mwm.so')
scale=1.e11
def solve(D):
    n=len(D)
    a=np.empty(n,dtype=np.int32)
    diag=np.zeros(4,dtype=np.int64)
    rc=s(n,D.ctypes.data,scale,a.ctypes.data,diag.ctypes.data)
    if rc:raise ValueError('primal/dual error',rc)
    return a,diag
def dist(X):
    D=X@X.T
    e=D.diagonal().copy();D*=-2;D+=e[:,None]+e[None,:]
    np.sqrt(np.maximum(D,0,out=D),out=D)
    return D
@lru_cache(None)
def info(k,n):
    sz=np.array(reg.group_sizes(k,n))
    g=np.repeat(np.arange(k),sz)
    a=list(combinations(range(k),2))
    mu=np.array([sz[i]*sz[j]/(n-1) for i,j in a])
    V=np.diag(mu)
    for i,(u,v) in enumerate(a):
        left=sz.copy(); left[[u,v]]-=1
        V[i]+=mu[i]*(np.array([left[r]*left[t]/(n-3) for r,t in a])-mu)
    assert np.max(np.abs(V-V.T))<1e-9 and np.linalg.eigvalsh(V).min()>0
    return g,np.triu_indices(k,1),mu,np.linalg.inv(V)
def run(d,r,X=None):
    k,n,p,c=d;sizes=reg.group_sizes(k,n)
    if X is None: X=reg.residuals(*reg.sample(d,r),sizes)
    D=dist(X)
    a,diag=solve(D)
    g,ix,mu,P=info(k,n)
    count=np.bincount(k*g+g[a],minlength=k*k).reshape(k,k)[ix]
    y=count-mu
    z=y@P@y
    return [*d,r,gammaincc(len(y)/2,z/2),z,diag[0]/(scale*4),*diag[1:],' '.join(map(str,count))]
