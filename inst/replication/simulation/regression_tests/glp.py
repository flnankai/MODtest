"""LPKsample 2.1 GLP, Fisher combination, four orders, k-means with 20 starts.
Uses the same groupwise leverage adjustment as the other methods.
"""
import os
for v in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):os.environ[v]='1'
import sys,ctypes,csv,time,math
from pathlib import Path
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent))
sys.dont_write_bytecode=True
import regression as reg
from functools import lru_cache
import numpy as np
from scipy.special import gammaincc
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh
from multiprocessing import Pool
lib=ctypes.CDLL(str(BASE/'cluster.so'))
P=ctypes.c_void_p
I=ctypes.c_int
cluster=lib.optimize
cluster.argtypes=[I,I,P,P,ctypes.c_uint64,I,P]
cluster.restype=ctypes.c_double
@lru_cache(None)
def setup(K,n):
    sizes=np.array(reg.group_sizes(K,n),np.int32)
    label=np.repeat(np.arange(K),sizes)
    t=np.arange(n,dtype=float)
    t=(t+.5)/n-.5
    Q,R=np.linalg.qr(t[:,None]**np.arange(5))
    return sizes,label,np.ascontiguousarray(Q[:,1:].T*np.sqrt(n-1))
def ranks(X):
    n,p=X.shape
    sort=X.argsort(axis=0)
    rank=np.empty((n,p),np.int32)
    rank[sort,np.arange(p)]=np.arange(n,dtype=np.int32)[:,None]
    return rank
def embed(Z,K,rng,dense=False):
    Z/=np.sqrt(np.einsum('ij,ij->i',Z,Z))[:,None]
    W=Z@Z.T; W+=.5;W*=W;np.fill_diagonal(W,0.)
    d=W.sum(1);ri=1./np.sqrt(d)
    W*=ri[:,None];W*=ri[None,:]
    if dense:
        e,V=eigh(W,check_finite=False)
    else:
        e,V=eigsh(W,k=K,which='LM',tol=1.e-9,v0=rng.standard_normal(len(d)))
    take=np.argsort(-np.abs(e))[1:K]
    return np.ascontiguousarray(V[:,take]*(ri*np.sqrt(d.sum()))[:,None])
def test(U,sizes,label,seed,nstart=20,detail=False):
    n=len(U);k=len(sizes)
    labs=np.empty(n,np.int32)
    obj=cluster(k,n,U.ctypes.data,sizes.ctypes.data,int(seed),nstart,labs.ctypes.data)
    if obj<0:raise ArithmeticError('empty kmeans')
    tab=np.bincount(label*k+labs,minlength=k*k).reshape(k,k)
    expected=np.outer(sizes,tab.sum(0))/n
    chi=np.sum((tab-expected)**2/expected)
    p=gammaincc(.5*(k-1)**2,.5*chi)
    return (p,labs,obj) if detail else p
def run(d,r,dense=False,detail=False,X=None):
    k,n,p,c=d
    sizes,label,S=setup(k,n)
    if X is None: X=reg.residuals(*reg.sample(d,r),sizes)
    rng=np.random.default_rng([261224162,*d,r])
    seeds=rng.bit_generator.random_raw(4)
    rank=ranks(X);even=rank
    ps=[]; aux=[]
    for j in range(4):
        ix=even if j%2 else rank
        z=S[j,ix]
        V=embed(z,k,rng,dense)
        pj,labs,obj=test(V,sizes,label,seeds[j],detail=True)
        ps.append(pj)
        if detail:aux.append((V,labs,obj))
        if j==0 and pj<.05:
            start=0
            for ng in sizes:
                sl=X[start:start+ng];sl-=np.median(sl,axis=0)[None,:];start+=ng
            even=ranks(X)
    u=float(gammaincc(4,-np.log(ps).sum())) if min(ps)>0 else 0.
    return (u,ps,aux) if detail else (u,*ps)
