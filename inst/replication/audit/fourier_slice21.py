"""Numerical checks of the identities used in Lemma 8.

Compare affine-section integration and Fourier inversion, including fixed-tilt
derivatives of the latter. This finite-dimensional calculation uses a smooth,
skewed density without the proof's truncation and checks identities, not rates.
Requires NumPy. No simulated data are used.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from collections import defaultdict
from math import pi

w=.50
amp=.32
mu=amp*w*np.exp(-w*w/2)
def corr(x):
    return 1+amp*np.sin(w*(x+mu))
def ell(x):
    return -.5*(x+mu)**2-.5*np.log(2*pi)+np.log(corr(x))
def score(x):
    return -(x+mu)+amp*w*np.cos(w*(x+mu))/corr(x)
def hess(x):
    return -1-amp*w*w*np.sin(w*(x+mu))/corr(x)-(amp*w*np.cos(w*(x+mu))/corr(x))**2

g,h=hermegauss(80)
h=h/np.sqrt(2*pi)
uv=np.stack(np.meshgrid(g,g),axis=-1).reshape(-1,2)
H=np.outer(h,h).ravel()*np.exp(.5*np.sum(uv**2,axis=1))
angles=np.arange(128)*2*pi/128
grid=angles/w-mu
k=np.arange(-30,31)
records=defaultdict(list)
def compare(name,x,y):
    delta=abs(x-y)
    records[name].append(delta)
    assert delta<1.e-8,(name,x,y)

def run(T,beta,e,theta,v,t):
    B=T.T@T
    detB=np.linalg.det(B)
    Y=B@beta+e
    N=np.linalg.svd(T.T,full_matrices=True)[2][-1]
    a,b=(T*beta).T
    da,db=(T*v).T
    x=T@np.linalg.solve(B,Y)+g[:,None]*N
    f=np.exp((ell(x)+t*(ell(x-a)+ell(x-b)-ell(x)-ell(x-a-b))).sum(axis=1))
    weights=h*np.exp(g*g/2)*np.sqrt(2*pi/detB)*f
    D0=np.sum(weights)
    weights=weights/D0
    q1=((1-t)*score(x)*(da+db)+t*score(x-a)*db+t*score(x-b)*da).sum(axis=1)
    q2=((1-t)*hess(x)*(da+db)**2+t*hess(x-a)*db**2+t*hess(x-b)*da**2).sum(axis=1)
    D1=weights@q1
    D2=weights@(q2+q1*q1)-D1*D1

    # Fourier transform of a Gaussian times a periodic factor, evaluated
    # using the Fourier coefficients of that factor and its derivatives.
    u=uv@np.linalg.cholesky(np.linalg.inv(B)).T
    z=theta+1j*u
    wt=H*np.exp(-z@Y)/(2*pi*np.sqrt(detB))
    deriv=-z@(B@v)
    J,J1,J2=wt,wt*deriv,wt*deriv**2
    marked=wt.copy()
    for i in range(3):
        x0=grid
        d=ell(x0-a[i])+ell(x0-b[i])-ell(x0)-ell(x0-a[i]-b[i])
        d1=-da[i]*score(x0-a[i])-db[i]*score(x0-b[i])+(da[i]+db[i])*score(x0-a[i]-b[i])
        d2=da[i]**2*hess(x0-a[i])+db[i]**2*hess(x0-b[i])-(da[i]+db[i])**2*hess(x0-a[i]-b[i])
        F=corr(x0)*np.exp(t*d)
        coeff=np.fft.fft(np.array([F,F*t*d1,F*(t*d2+(t*d1)**2)]),axis=1)[:,k]/len(x0)
        s=(z@T[i])[:,None]
        a0=s+1j*w*k
        ker=np.exp(.5*a0**2-mu*s)
        M,M1,M2=coeff@ker.T
        J,J1,J2=J*M,J1*M+J*M1,J2*M+2*J1*M1+J*M2
        marked*=((ker*(a0-mu))@coeff[0]) if i<2 else M
    I0,I1,I2=map(np.sum,(J,J1,J2))
    compare("slice mass", D0,I0)
    compare("log-density directional derivative",D1,I1/I0)
    compare("log-density directional curvature",D2,I2/I0-(I1/I0)**2)
    compare("conditional two-row moment",weights@(x[:,0]*x[:,1]),marked.sum()/I0)

if __name__=='__main__':
    rng=np.random.default_rng(202612291)
    for rho in [-.25,.15,.35]:
        Q=np.linalg.qr(rng.normal(size=(3,2)))[0]
        T=Q@np.array([[1.,rho],[0.,np.sqrt(1-rho**2)]])
        e=.1*rng.normal(size=2)
        beta=.4*rng.normal(size=2)
        for theta in [np.zeros(2),.3*rng.normal(size=2)]:
            for t in (0.,.5,1.):
                for v in [np.array([1.,0.]),np.array([0.,1.]),np.array([.6,-.8])]:
                    run(T,beta,e,theta,v,t)
    for key,deltas in records.items():
        print(f"{key}: {len(deltas)} checks, max absolute discrepancy {max(deltas):.3e}")
