"""Finite checks for the tilt and projection identities in Lemmas 8 and 9.
Use python3 -B audit/tilt_moments23.py with NumPy and SciPy.
These tests verify algebra and quadrature, not the uniform asymptotic rates.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import root
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite_e import hermegauss
rng=np.random.default_rng(2026122923)
def frame(m,d):
    U=np.linalg.qr(rng.standard_normal((m,d)),mode='reduced')[0]
    D=np.sqrt(1-(U*U).sum(axis=1))
    return np.linalg.qr(D[:,None]*U,mode='reduced')[0]
def overlap(m,d):
    while True:
        U,V=frame(m,d),frame(m,d)
        if np.linalg.norm(U.T@V,2)<.45:
            return U,V
def disk(k):
    r,w=leggauss(k)
    r=(r+1)*2.5
    theta=np.arange(2*k)*np.pi/k
    pts=(r[:,None,None]*np.stack((np.cos(theta),np.sin(theta)),axis=1)).reshape(-1,2)
    return pts,np.log(np.repeat(2.5*w*r*np.pi/k,2*k))
# At t=0 take a centered, skewed location mixture of two normals.
# Its transform is explicit. Compare integrated phase derivatives with
# independent finite differences of log integral of the transform modulus.
def checktilt(T,y,k):
    u,logw=disk(k)
    def obj(th):
        z=(th+1j*u)@T.T
        a=.75*np.exp(-.2*z);b=.25*np.exp(.6*z)
        ell=(.5*z*z+np.log(a+b)).sum(axis=1)-(th+1j*u)@y
        val=logsumexp(logw+ell.real)
        d=(z+(-.2*a+.6*b)/(a+b))@T-y
        weights=np.exp(logw+ell.real-val)
        return val,weights@d.real,weights@np.exp(1j*ell.imag)
    th0=np.linalg.solve(1.12*(T.T@T),y)
    sol=root(lambda th:obj(th)[1],th0,tol=1e-11)
    th=sol.x
    val,grad,phase=obj(th)
    eps=2e-5
    fd=np.array([(obj(th+eps*v)[0]-obj(th-eps*v)[0])/(2*eps) for v in np.eye(2)])
    assert np.linalg.norm(grad)<1e-9 and abs(phase.imag)<1e-10 and phase.real>.9
    return th, np.linalg.norm(fd-grad), np.linalg.norm(grad)
errs=[]
for m in [12,24,48]:
    for j in range(4):
        T=np.hstack(overlap(m,1))
        y=rng.standard_normal(2)
        a,_,_=checktilt(T,y,22)
        b,e1,e2=checktilt(T,y,32)
        errs.append([np.linalg.norm(a-b),e1,e2])
E=np.max(errs,axis=0)
assert np.all(E<5e-8)
print('Non-Gaussian tilt, 12 designs, maximum errors')
for desc,x in zip(('two quadratures','gradient versus finite differences','stationarity'),E):
    print(desc,'%.3g'%x)
# For standard normal rows and e=0 use the untruncated reference law.
# Columns of beta are N(0,B^{-1}), and those of beta_0 are N(0,B).
# E(a_i^T b_i)^2=p s_i t_i + p(p+1) c_i^2 by Wick's formula.
# Integrate exactly up to rounding by a tensor-product degree-five rule.
err=[];cnt=0
nodes,wt=hermegauss(3);wt/=np.sqrt(2*np.pi)
for m in (12,32,64):
    for d,p in [(1,1),(1,2),(1,3),(2,1),(2,2)]:
        U,V=overlap(m,d)
        T=np.hstack((U,V));B=T.T@T;R=U.T@V
        idx=np.indices((3,)*(2*d*p)).reshape(2*d*p,-1).T
        zz=nodes[idx].reshape(-1,p,2*d)
        weights=wt[idx].prod(axis=1)
        for S in [B,np.linalg.inv(B)]:
            beta=zz@np.linalg.cholesky(S).T
            b,g=beta[:,:,:d],beta[:,:,d:]
            a1=b@U.T;a2=g@V.T
            val=(((a1*a2).sum(axis=1))**2).sum(axis=1)
            gd=((g@R.T)**2+(b@R)**2).sum(axis=(1,2))
            s=np.sum((U@S[:d,:d])*U,axis=1)
            t=np.sum((V@S[d:,d:])*V,axis=1)
            c=np.sum((U@S[:d,d:])*V,axis=1)
            ev=p*s@t+p*(p+1)*c@c
            eg=p*np.trace(R.T@R@S[d:,d:]+R@R.T@S[:d,:d])
            err.append([abs(weights@val-ev),abs(weights@gd-eg)])
            cnt+=1
E=np.max(err,axis=0)
assert np.all(E<1e-10)
print('Gaussian projection moment identities,',cnt,'cases, maximum errors')
print('mixed shift %.3g, squared section gradient %.3g'%tuple(E))
