from glp import *
from scipy.sparse.linalg import LinearOperator
from scipy.linalg.blas import dsymv
import glp
g=ctypes.CDLL(str(BASE/'precise.so'))
g.prepare.argtypes=[I,I,P,P,P]
g.prepare.restype=None
@lru_cache(None)
def getbuf(n):return np.empty((n,n)),np.empty(n)
def qembed(Z,k,rng,dense=False):
    n,p=Z.shape
    A,d=getbuf(n)
    assert Z.flags.c_contiguous and n<=1024 and Z.dtype==np.float64
    g.prepare(n,p,Z.ctypes.data,A.ctypes.data,d.ctypes.data)
    AT=A.T
    Aop=LinearOperator((n,n),matvec=lambda v:dsymv(1.,AT,v),dtype='d')
    w,Q=eigsh(Aop,k=k-1,which='LM',tol=1.e-9,ncv=24,v0=rng.standard_normal(n))
    return np.ascontiguousarray(Q[:,np.argsort(-np.abs(w))]*(d*np.sqrt((1/d**2).sum()))[:,None])
def compute(d,r,detail=False,X=None):
    old=glp.embed
    try:
      glp.embed=qembed
      return run(d,r,detail=detail,X=X)
    finally:
      glp.embed=old
