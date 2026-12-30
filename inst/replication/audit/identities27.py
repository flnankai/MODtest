"""Finite checks for S3, Lemmas 7-9 and Theorem 5. No simulation archive is changed."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ndtr, expit
from scipy.stats import norm
rng=np.random.default_rng(122927)
# A ball in one dimension. The direct log derivative uses endpoint densities.
nodes,weights=leggauss(100)
err=0.;ncase=0
for x in [-2.,-.75,.6,1.6]:
    for h in [.03,.15,.6,1.]:
        for a in [.0,.65,1.5]:
            def dens(t):
                return .75*norm.pdf(t+a)+.25*norm.pdf(t-a)
            def score(t):
                return -t+a*(2*expit(2*a*t-np.log(3))-1)
            def hess(t):
                u=expit(2*a*t-np.log(3))
                return -1+4*a*a*u*(1-u)
            def cdf(t):
                return .75*ndtr(t+a)+.25*ndtr(t-a)
            hi=x+h;lo=x-h
            q=cdf(hi)-cdf(lo)
            exact=(score(hi)*dens(hi)-score(lo)*dens(lo))/q-((dens(hi)-dens(lo))/q)**2
            xx=x+h*nodes
            w=weights*dens(xx);w/=w.sum()
            cov=w@((score(xx)-w@score(xx))**2)
            err=max(err,abs(w@hess(xx)+cov-exact))
            assert cov <= ((1+a*a)*h)**2+1e-11
            ncase+=1
assert err<1.e-10
print(f'Log small-ball Hessian: {ncase} checks, max absolute discrepancy {err:.3g}')
# Direct quadrature of the squared score residual for nonsymmetric densities.
err=0.;count=0
nodes,weights=leggauss(360)
for a in [0.,.4,.8,1.2,2.]:
    for prob in [.16,.30,.50,.79]:
        x=14*nodes
        fa=prob*norm.pdf(x-a);fb=(1-prob)*norm.pdf(x+a)
        s=-x+a*(fa-fb)/(fa+fb);w=14*weights*(fa+fb)
        mu=w@x;sig=np.sqrt(w@((x-mu)**2))
        j=w@((sig*s+(x-mu)/sig)**2)
        fisher=sig**2*(w@(s**2))
        for r in [0.,1e-5,.1,.24,.46]:
            q=r*r
            exact=-np.log1p(-q)-fisher*q/(1-q)
            z=q*(nodes+1.)/2
            value=-j*q/(1-q)-q/2*(weights@(z/(1-z)**2))
            assert exact<=1e-12
            err=max(err,abs(exact-value));count+=1
assert err<1.e-11
print(f'Signed information and determinant decomposition: {count} checks, max error {err:.3g}')
# Divergence theorem on the untrimmed disk. K(z)=b^T z + z^T S z/2 + sum w(exp(v^Tz)-1).
# The last terms break symmetry. All covariances here are bilinear.
theta=2*np.pi*np.arange(240)/240
unit=np.array([np.cos(theta),np.sin(theta)]).T
xx,ww=leggauss(54)
err=0.;scale=0.
for i in range(36):
    r=[.8,1.7,3.2,5.][i%4]
    A=rng.normal(size=(2,2));S=np.eye(2)+A@A.T*.2
    b=rng.normal(size=2)*.13
    v=rng.normal(size=(2,3))*.26;weight=rng.uniform(.08,.3,3)
    H=np.array([[1.,.15],[.15,1.]])
    def vals(u):
        z=1j*u
        ee=np.exp(z@v)
        val=np.exp(z@b+(z@S*z).sum(1)/2+(ee-1)@weight)
        l=b+z@S+(ee*weight)@v.T
        # K_beta is the derivative of the last term if weight_j(beta)=weight_j*exp(v_j^T beta).
        h=((ee-1)*weight)@v.T-z@H
        return val,h,l,ee
    radius=r*(xx+1)/2
    u=(unit[None,:,:]*radius[:,None,None]).reshape(-1,2)
    a=np.repeat(ww*r/2*radius*2*np.pi/len(unit),len(unit))
    f,h,l,ee=vals(u);z=a@f;w=a*f/z
    beta=w@h
    lhs=(h-beta).T@(l*w[:,None])+(v*((w@ee)*weight))@v.T-H
    f,h,_,_=vals(unit*r)
    rhs=(h-beta).T@(unit*f[:,None])*(2*np.pi*r/len(unit))/(1j*z)
    err=max(err,np.max(abs(lhs-rhs)));scale=max(scale,np.max(abs(rhs)))
assert err<1.e-11 and scale>.05
print(f'Disk surface identity: 36 checks, max error {err:.3g}, largest boundary term {scale:.3g}')
# Independent partial derivatives at fixed observation and at fixed section.
err=0.
for t in range(120):
    p=3;d=2
    u,v=rng.normal(size=(2,d))*.17;b,c=rng.normal(size=(2,d,p))
    X=rng.normal(size=p);a=u@b;e=v@c;y=X-a-e
    def ell(x):return -(x*x).sum()/2+.2*np.sin(x).sum()
    def s(x):return -x+.2*np.cos(x)
    def mixed(x,a,e):return ell(x-a)+ell(x-e)-ell(x)-ell(x-a-e)
    B,C=rng.normal(size=(2,d,p));da=u@B;de=v@C
    for move in (0,1):
        deriv=(s(X-e)-s(X))@da+(s(X-a)-s(X))@de if move else (s(y)-s(X-a))@da+(s(y)-s(X-e))@de
        def fun(t):return mixed(X+move*t*(da+de),a+t*da,e+t*de)
        eps=1.e-3
        num=(8*(fun(eps)-fun(-eps))-fun(2*eps)+fun(-2*eps))/(12*eps)
        err=max(err,abs(deriv-num))
assert err<1.e-9
print(f'Two gradients: 240 directional checks, max error {err:.3g}')
# Compare all events using separate joint tables for original and smoothed arrays.
err=0.;count=0;ratio=0.
for i in range(100):
    n=10;k=5
    labels=rng.integers(0,k,n);bad=rng.random(n)<.13
    p=rng.dirichlet(np.ones(n));q=.66*p+.34*rng.dirichlet(np.ones(n))
    x=(p[:,None]*np.eye(k)[labels]);y=q[:,None]*np.eye(k)[labels]
    rare=rng.random(n)*.12
    x[bad]=p[bad,None]*rng.dirichlet(np.ones(k),bad.sum())
    y[bad]=q[bad,None]*rng.dirichlet(np.ones(k),bad.sum())
    y[~bad]=y[~bad]*(1-rare[~bad,None])+q[~bad,None]*rare[~bad,None]*rng.dirichlet(np.ones(k),(~bad).sum())
    tv=.5*sum(abs(p-q));r=q[~bad]@rare[~bad]
    for mask in range(2**k):
        D=(mask>>np.arange(k))&1
        good=(~bad)&(D[labels]>0)
        vals=[y.sum(0)@D, q[good].sum()-r, p[good].sum()-r-tv, x.sum(0)@D-p[bad].sum()-r-tv]
        err=max(err,max(np.diff(vals)))
        ratio=max(ratio,abs((x-y).sum(0)@D)/(p[bad].sum()+tv+r));count+=1
assert err<1e-12
print(f'Stable event comparisons: {count}, max violation {err:.3g}, max abs difference / bound {ratio:.4f}')
