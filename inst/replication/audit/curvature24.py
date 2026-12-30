"""Local numerical identities for the v24 audit. Run with NumPy and SciPy.
Analytic derivatives are compared with finite differences of the same
quadrature. This does not test an asymptotic approximation or estimate size.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite_e import hermegauss
from scipy.special import logsumexp
from scipy.optimize import root
rng=np.random.default_rng(2026122924)
def pair(m):
    while True:
        W=rng.normal(size=(m,2))
        W/=np.linalg.norm(W,axis=0)
        T=W*np.sqrt(1-W**2)
        T/=np.linalg.norm(T,axis=0)
        if abs(T[:,0]@T[:,1])<.35: return T
# Symmetric quadrature on a disk for the Fourier variable.
r,w=leggauss(15)
r=2*(r+1)
theta=np.arange(32)*2*np.pi/32
u=(r[:,None,None]*np.stack([np.cos(theta),np.sin(theta)],axis=1)).reshape(-1,2)
weight=np.repeat(2*r*w*2*np.pi/32,32)
# Centered skew normal location mixture with unit within-component variance.
x,w=hermegauss(30)
x=np.r_[x-.2,x+.6]
w=np.r_[w*.75,w*.25]/np.sqrt(2*np.pi)
def deriv(v):
    t=np.stack([np.log(.75)-(v+.2)**2/2,np.log(.25)-(v-.6)**2/2],axis=0)
    l=logsumexp(t,axis=0)
    gamma=np.exp(t[1]-l)
    return l,-(v+.2)+.8*gamma,-1+.64*gamma*(1-gamma)
def check(T,t,beta,e):
    Gram=T.T@T
    def value(th,b):
        a1,a2=T[:,0,None]*b[0],T[:,1,None]*b[1]
        l1,s1,h1=deriv(x-a1)
        l2,s2,h2=deriv(x-a2)
        l,s,h=deriv(x-a1-a2)
        shift=l1+l2-l-deriv(x)[0]
        db=t*np.stack([(s-s1)*T[:,0,None],(s-s2)*T[:,1,None]],axis=-1)
        y=Gram@b+e
        z=th+1j*u
        M=w*np.exp((z@T.T)[:,:,None]*x+t*shift)
        factors=M.sum(-1)
        W=M/factors[:,:,None]
        logJ=np.log(factors).sum(axis=1)-z@y
        Z=logsumexp(np.log(weight)+logJ.real)
        nu=weight*np.exp(logJ.real-Z)
        EX=W@x
        g=(EX@T-y).real
        H=(T.T@((nu@((W@(x*x))-EX**2).real)[:,None]*T))
        grad=nu@g
        H+=(g-grad).T@(nu[:,None]*(g-grad))
        # Fixed theta derivative of the real integral on the disk in direction v.
        v=np.array([.6,-.8]);a,bb=(T*v).T
        d1=db@v
        d2=t*((h1-h)*a[:,None]**2+(h2-h)*bb[:,None]**2-2*h*(a*bb)[:,None])
        avg=(W*d1).sum(-1)
        dl=avg.sum(1)-z@(Gram@v)
        ddl=((W*(d2+d1**2)).sum(-1)-avg**2).sum(1)
        J=weight*np.exp(logJ)
        assert J.sum().real>0 and abs(J.sum().imag)<1e-10
        J/=J.sum()
        return Z,grad,H,(np.log((weight@np.exp(logJ)).real)),(J@dl).real,(J@(ddl+dl**2)-(J@dl)**2).real
    th=root(lambda a:value(a,beta)[1],np.linalg.solve(1.12*Gram,Gram@beta+e),tol=1.e-10).x
    v=np.array([.6,-.8]); est=[]
    for a in [th,th+np.array([.15,-.25])]:
        _,g,H,Q,d1,d2=value(a,beta)
        eps=2.e-5
        Hfd=np.array([(value(a+eps*w,beta)[1]-value(a-eps*w,beta)[1])/(2*eps) for w in np.eye(2)]).T
        eps=4.e-4
        lo=value(a,beta-eps*v)[3];hi=value(a,beta+eps*v)[3]
        est.append([np.max(abs(Hfd-H)),abs((hi-lo)/(2*eps)-d1),abs((hi+lo-2*Q)/eps**2-d2)])
        assert np.linalg.eigvalsh(H).min()>0
    return est
cases=[]
for m in (12,22,37):
    for k in range(2):
        T=pair(m); b=.45*rng.normal(size=2); e=.03*rng.normal(size=2)
        for t in (0.,.5,1.): cases+=check(T,t,b,e)
a=np.max(cases,axis=0)
print(len(cases),"evaluation points for t in {0, 1/2, 1}")
print("Maximum absolute errors, Hessian of Phi %.4g, fixed-tilt first %.4g and second %.4g derivatives"%tuple(a))
assert a[0]<1.e-7 and max(a[1:])<2.e-6
# Shifted array likelihood identity for general and rank-deficient design pairs.
err=[]
for m in (8,15,40):
    for p in (1,4,9):
        for k in range(4):
            T=pair(m)
            for v in (T[:,1],T[:,0],-T[:,0]):
                y=rng.normal(size=(m,p))
                a=T[:,0,None]*rng.normal(size=p)
                b=v[:,None]*rng.normal(size=p)
                l=lambda w:deriv(w)[0]
                Delta=np.sum(l(y+a)+l(y+b)-l(y)-l(y+a+b))
                bound=np.linalg.norm(a)*np.linalg.norm(b)
                assert abs(Delta)<=bound+1.e-12
                # Evaluate the integral mixed Hessian directly.
                z,w=leggauss(12);z=(z+1)/2;w=w/2
                arg=y+z[:,None,None,None]*a+z[:,None,None]*b
                I= -np.einsum('i,j,ijmn,mn->',w,w,deriv(arg)[2],a*b)
                err.append(abs(I-Delta))
print(len(err),"mixed difference checks including",2*len(err)//3,"singular pairs; maximum error %.4g"%max(err))
assert max(err)<1.e-10
