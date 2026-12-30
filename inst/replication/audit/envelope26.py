"""Finite checks of the shift envelope and coupling in S.3.2.
Run with python3 -B audit/envelope26.py.  Requires NumPy only.
The integration laws used here are finite quadrature laws. No asymptotic
rate or conditioning statement is inferred from these checks.
"""
import numpy as np
rng = np.random.default_rng(292026)
max_ratio = max_error = 0.
count = partial = 0

def logf(x):
    return -x**2 / 2 + .35*np.cos(.7*x)
def score(x):
    return -x-.245*np.sin(.7*x)
C = 1 + .35*.7**2
for m in (8, 15, 27):
    for d in (1, 2):
        for overlap in (0., .1, .32):
            Q = np.linalg.qr(rng.normal(size=(m, 2*d)))[0]
            U = Q[:, :d]
            V = overlap*U + np.sqrt(1-overlap**2)*Q[:, d:]
            T = np.column_stack((U,V))
            B = T.T @ T
            rho = np.linalg.norm(U,axis=1)+np.linalg.norm(V,axis=1)
            x = rng.normal(size=(320,m))
            b0 = x @ T
            normal = np.linalg.norm(b0,axis=1)
            weights = np.exp(.35*np.cos(.7*x).sum(axis=1))
            weights /= weights.sum()
            # R controls the closed ball. K is independent of the shift.
            R = np.quantile(normal,.88)
            emax = .06*R
            R0 = (1+overlap)*R + emax
            K = ((np.linalg.norm(b0[:, :d],axis=1)<=R0)
                 & (np.linalg.norm(b0[:, d:],axis=1)<=R0))
            z = np.linspace(-3.8,3.8,31)
            w = np.exp(logf(z))
            w /= w.sum()
            def terms(b):
                a, c = b[:,:d] @ U.T, b[:,d:] @ V.T
                G = np.column_stack(((score(x-c)-score(x))@U,
                                     (score(x-a)-score(x))@V))
                a,c = a[:,:,None],c[:,:,None]
                D = logf(z-a)+logf(z-c)-logf(z)-logf(z-a-c)
                sqrtV = np.sqrt(np.sqrt(D**4 @ w).sum(axis=1))
                return G,sqrtV
            G0,r0 = terms(b0)
            base = r0*r0 + (G0*G0).sum(axis=1)
            # From ||G-G0|| <= C||b-b0|| and the mean value theorem for D,
            # |sqrt V - sqrt V0|^2 <= C^2(2R0)^2 sum rho_i^4 ||b-b0||^2.
            coeff = C**2*(1+(2*R0)**2*(rho**4).sum())
            envelope = 4*weights@(K*base)+2*coeff*(overlap*R+emax)**2
            for j in range(9):
                e = rng.normal(size=2*d)
                e *= emax*(j/8)/np.linalg.norm(e)
                b = np.linalg.solve(B,(b0-e).T).T
                good = np.linalg.norm(b,axis=1)<=R
                prob = weights @ good
                assert .5<=prob<=1 and not np.any(good&~K)
                partial += int(prob<1-1e-12)
                G,r = terms(b)
                diff = ((G-G0)**2).sum(axis=1)+(r-r0)**2
                assert np.all(diff[good]<=coeff*((b-b0)**2).sum(axis=1)[good]+1e-12)
                cond = weights @ (good*(r*r+(G*G).sum(axis=1)))/prob
                assert cond<=envelope+1e-12
                max_ratio=max(max_ratio,cond/envelope)
                count+=1
print("Shift envelope: %d finite cases, %d proper truncations." % (count,partial))
print("Largest conditional expectation divided by explicit envelope: %.6f" % max_ratio)
# Synthetic finite coupling: both original/smoothed pairs are recovered
# after integrating out the other pair, including disjoint support.
for j in range(120):
    X,Y = rng.random((2,10))
    if j%3==0:
        Y=X.copy()
    if j%3==1:
        X[:5]=Y[5:]=0.
    X/=X.sum()
    Y/=Y.sum()
    a=np.minimum(X,Y)
    gamma=np.diag(a)
    if (X-a).sum()>1e-14:
        gamma+=np.outer(X-a,Y-a)/(X-a).sum()
    K1,K2 = rng.random((2,10,7))
    K1/=K1.sum(axis=1)[:,None]
    K2/=K2.sum(axis=1)[:,None]
    joint = np.einsum("ij,ia,jb->ijab",gamma,K1,K2)
    max_error=max(max_error,abs(joint.sum(axis=(1,3))-K1*X[:,None]).max(),
                  abs(joint.sum(axis=(0,2))-K2*Y[:,None]).max(),
                  abs(1-np.trace(gamma)-.5*abs(X-Y).sum()))
assert max_error<5e-14
print("Coupling: 120 kernel pairs, maximum marginal or TV error %.3g."%max_error)
