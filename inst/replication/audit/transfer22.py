"""Finite-dimensional checks for Lemmas 8--9 and Theorem 5.
Only algebra and quadrature are checked here, not asymptotic bounds.
Run python3 -B transfer22.py. Requires NumPy.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from numpy.polynomial.legendre import leggauss

rng=np.random.default_rng(220291)
results={}
def compare(name,a,b,tol=2.e-10):
    err=float(np.max(np.abs(a-b)))
    n,e=results.get(name,(0,0.))
    assert err<tol,(name,a,b)
    results[name]=(n+1,max(e,err))

# Smooth non-Gaussian row law proportional to exp(-x^2/2+0.35 cos(0.7 x)).
# Integrate over the two free coordinates of a 4-row affine section.
# Use different nodes for the free coordinates and for the path in t.
g,h=hermegauss(43)
t,tw=leggauss(20)
nodes=np.array(np.meshgrid(g,g)).reshape(2,-1).T
weight=np.outer(h,h).ravel()
def ell(x): return -.5*x*x+.35*np.cos(.7*x)
def score(x): return -x-.245*np.sin(.7*x)
for _ in range(24):
    T=rng.normal(size=(4,2))
    T/=np.linalg.norm(T,axis=0)
    if abs(T[:,0]@T[:,1])>.8:
        T=np.linalg.qr(T)[0]
    B=T.T@T
    N=np.linalg.svd(T.T,full_matrices=True)[2][2:].T
    v=rng.uniform(-.6,.6,size=2)
    e=rng.uniform(-.25,.25,size=2)
    Y0=nodes@N.T+T@np.linalg.solve(B,e)
    x=Y0+T@v
    a,b=(T*v).T
    lm=(ell(x)+.5*x*x).sum(axis=1)
    d=(ell(x-a)+ell(x-b)-ell(x)-ell(Y0)).sum(axis=1)
    # The gradient along a section is different from that at fixed row data.
    grad_x=np.column_stack(((score(Y0)-score(x-a))@T[:,0],
                            (score(Y0)-score(x-b))@T[:,1]))
    grad_full=grad_x+(score(x-a)+score(x-b)-score(x)-score(Y0))@T
    grad_path=np.column_stack(((score(x-b)-score(x))@T[:,0],
                               (score(x-a)-score(x))@T[:,1]))
    compare('mixed shift gradient on the affine section',grad_full,grad_path)
    dh=score(x)@T+grad_path
    def moments(s):
        r=weight*np.exp(lm+s*d)
        w=r/r.sum()
        return (np.log(r.sum()),w@d,w@((d-w@d)**2),w@dh,(w*(d-w@d))@dh)
    lo= moments(0.)
    hi= moments(1.)
    kl=0.
    cov=0.
    for s,q in zip((t+1)/2,tw/2):
        ms=moments(s)
        kl+=q*(1-s)*ms[2]
        cov+=q*ms[4]
    compare('conditional relative entropy',hi[0]-lo[0]-lo[1],kl)
    compare('integrated score covariance',hi[3]-lo[3],cov)
# Arbitrary nonuniform design leverage, independent of the projection matrix
# identities checked in the other files. Test the row aggregation algebra.
for m in [8,19,31,60]:
 for d in [1,2,3]:
  for p in [1,4,9]:
   for rep in range(4):
    W=rng.normal(size=(m,d))
    W[0]*=2
    U=np.linalg.qr(W)[0]
    V=np.linalg.qr(rng.normal(size=(m,d)))[0]
    X=rng.normal(size=(m,p))
    h=(U*U).sum(1)
    k=(V*V).sum(1)
    A=np.linalg.norm(X,axis=1)**2
    b=V@(V.T@X)
    assert h@A<=np.linalg.norm(h)*np.linalg.norm(A)+1.e-10
    assert np.sum(np.linalg.norm(b,axis=1)**4)<=np.linalg.norm(V.T@X)**4*(k@k)+1.e-9
    # For standard normal errors the two smoothed projected laws have
    # known covariance. Compute their likelihood product by two determinants.
    e=.12+.21*rep
    a=1-e*e
    I=np.eye(m)
    S=I-a*U@U.T
    C=I-a*V@V.T
    R=U.T@V
    logdet=lambda M:np.linalg.slogdet(M)[1]
    L=logdet(S)+logdet(C)+logdet(np.linalg.inv(S)+np.linalg.inv(C)-I)
    compare('Gaussian log likelihood product',-.5*p*L,-.5*p*logdet(np.eye(d)-a*a*R.T@R))
for label,(n,err) in results.items():
    print(label, n, 'maximum absolute error %.4g'%err)
print('Row norm inequalities: 144 designs, 288 checks.')
