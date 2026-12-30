"""Finite checks for the v28 proof changes. Run with Python, NumPy, SciPy.
These checks exercise identities and boundary cases, not asymptotic rates.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
from itertools import product
from math import comb
import numpy as np
from scipy.special import roots_hermitenorm
from scipy.stats import chi2
rng=np.random.default_rng(281229)
# Test the three transferred derivatives of T. f_0 is Gaussian here,
# with mean mu and covariance V. The test log density is a negative
# quadratic plus a sum of cosines. All three targets have closed forms.
worst=np.zeros(3)
count=0
for p in (1,2,3):
    nodes,wt=roots_hermitenorm(22)
    grid=np.array(list(product(range(len(nodes)), repeat=p)))
    mass=(wt[grid]/np.sqrt(2*np.pi)).prod(1)
    for it in range(24):
        C=rng.normal(size=(p,p))/np.sqrt(p)
        V=0.4*np.eye(p)+0.4*C@C.T
        iv=np.linalg.inv(V)
        mu=rng.normal(size=p)*.22
        X=nodes[grid]@np.linalg.cholesky(V).T+mu
        score=-(X-mu)@iv
        z=rng.normal(size=p)*.16
        s=1-rng.uniform(-.15,.15)
        u=rng.normal(size=p)
        u/=np.linalg.norm(u)
        freq=rng.normal(size=(4,p))
        freq/=np.linalg.norm(freq,axis=1,keepdims=True)
        freq*=.9
        phase=rng.normal(size=4)
        c=rng.normal(size=4)*.27
        v=np.diag(freq@V@freq.T)
        B=(s*mu-z)@freq.T+phase
        coeff=c*v*np.exp(-s*s*v/2)
        exact=np.array([
            -coeff@(s*v*np.cos(B)+(freq@mu)*np.sin(B)),
            -coeff@((freq@u)*np.sin(B)),
            coeff@(v*np.cos(B))])
        trace=-np.trace(V)-np.cos((s*X-z)@freq.T+phase)@(c*v)
        div=np.array([p+(X*score).sum(1),score@u,((score@V)*score).sum(1)-p])
        via=(div@(trace*mass))/np.array([s,s,s*s])
        worst=np.maximum(worst,abs(via-exact))
        count+=1
assert worst.max()<1e-11
print("Lemma 7 translated density: %d cases, %d derivatives"%(count,3*count))
print("max errors for alpha, direction, trace", *["%.3g"%a for a in worst])
# Lemma 4. Compare the two tails for independent Rademacher padding,
# including variance zero and variance one. Values of S may be asymmetric.
cases=0
for n in (4,7,10,20):
    for sigma in (0.,.3,.71,.95,1.):
        for prob in (.2,.5,.8):
            a=(np.array([0.,1.])-prob)/(prob*(1-prob))**.5*sigma
            px=np.array([1-prob,prob])
            b=(2*np.arange(n+1)-n)*np.sqrt((1-sigma**2)/n)
            pr=np.array([comb(n,j) for j in range(n+1)])/2**n
            assert abs(px@(a*a)+pr@(b*b)-1)<1e-13
            for z in np.arange(0,4,.05):
                r=px@((np.abs(a[:,None]+b)>z)@pr)
                assert px@(np.abs(a)>z)<=2*r+1e-14
                cases+=1
print("Lemma 4 conditional tail inequalities",cases)
# Exact critical-value equality. Rank one with repeated coordinates
# versus independent active coordinates. Flat zero-only graphs separate.
cases=0
for k in (0,1,2,3,10):
    for alpha in (.001,.01,.05,.1,.2,.5,.9):
        if k==0:
            assert (0>0)==(1<alpha)
            cases+=1
            continue
        cutoff=chi2.ppf((1-alpha)**(1/k),1)
        for T in [0.,cutoff*.999,cutoff*1.001,*np.arange(.01,16,.2)]:
            assert (T>cutoff)==(1-chi2.cdf(T,1)**k<alpha)
            cases+=1
print("Exact MOD cutoff comparisons", cases)
# Two distinctions in Theorem 5. Check a pooled fallback and
# a restriction vanishing along a coordinate line with nonzero transverse derivative.
X=np.array([0.,0.,1.])
def H(x): return x[0]*(x[1]**2+x[2])
assert all(H(np.array([0.,v,1.]))==0. for v in (-2.,0.,1.))
assert H(X+np.eye(3)[0])==1.
m=10
W=[np.arange(1.,m+1)[:,None],np.eye(m)[:,:1]]
proj=[np.eye(m)-w@np.linalg.solve(w.T@w,w.T) for w in W]
good=[np.min(np.diag(P))>0 for P in proj]
assert good==[True,False]
E=rng.standard_normal((m,3))
group1=proj[0]@E/np.sqrt(np.diag(proj[0]))[:,None]
assert np.linalg.norm(group1)>0 and not all(good)
print("Theorem 5 coordinate-line restriction and group vs pooled event checks passed")
