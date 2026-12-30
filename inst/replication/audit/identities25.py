"""Finite checks for the matching, tie and mixed-shift arguments. Run python3 -B audit/identities25.py."""
from itertools import combinations, product
import numpy as np
from math import comb
from scipy.special import logsumexp
from scipy.integrate import quad
from scipy.stats import norm
from numpy.linalg import norm as length, svd, qr, solve

def matchings(v):
    if len(v)==0:
        yield ()
    elif len(v)%2:
        for a in v:
            yield from matchings([i for i in v if i!=a])
    else:
        for b in v[1:]:
            for x in matchings([i for i in v if i not in (v[0],b)]):
                yield ((v[0],b),)+x

def matchcheck():
    nm=ncase=0
    ratio=err=worstvar=0.
    for n in range(4,10):
        m=n//2
        edges=list(combinations(range(n),2))
        hits=np.zeros(len(edges),int)
        for k,M in enumerate(matchings(list(range(n))),1):
            assert len(set(sum(M,())))==2*m
            for e in M:hits[edges.index(e)]+=1
        assert np.all(hits*comb(n,2)==k*m)
        nm+=k
        X=np.asarray(list(product([0.,1.], repeat=n)))
        for pr in (np.full(n,.29),np.linspace(.08,.81,n),np.linspace(.4,.55,n)):
            weights=np.prod(np.where(X,pr,1-pr),axis=1)
            D=np.array([(X[:,i]==X[:,j]) for i,j in edges],float).T
            Y=D-weights@D
            H=Y.mean(1)
            err=max(err,np.max(abs(H-Y@(hits/(k*m)))))
            worstvar=max(worstvar,4*m*(weights@(H*H)))
            for u in (-6,-3,-1,.1,1,3,6):
                ratio=max(ratio,logsumexp(np.log(weights)+u*H)/(u*u/(8*m)))
                ncase+=1
    assert err<1e-12 and ratio<1+1e-10 and worstvar<=1+1e-10
    print('matchings',nm,'mgf cases',ncase,'mean identity max error %.3g'%err,
          'max log-mgf/bound %.6f'%ratio,'max 4m*variance %.6f'%worstvar)

def checkties():
    full=tri=stars=ranks=0
    for n in range(4,11):
        N=comb(n,2)
        def families(F,rem):
            if F:yield F
            while rem:
                a=rem.pop()
                yield from families(F+[a],[b for b in rem if a&b])
        for F in families([],[set(e) for e in combinations(range(n),2)]):
            size=len(F)
            if set.intersection(*F):stars+=1
            else:
                assert size==len(set.union(*F))==3
                tri+=1
            assert size<=n-1
            for count in range(N-size+1):
                for r in range(count+1,count+size+1):
                    assert 0<=count+size-r<=n-2
                    ranks+=1
            full+=1
    print('pairwise intersecting families',full,'common vertex',stars,'triangle',tri,'rank checks',ranks)

def shifts():
    rng=np.random.default_rng(250013)
    err=0.
    count=0
    for m,d in [(15,1),(25,2),(32,3),(65,5)]:
        for _ in range(60):
            Q=qr(rng.normal(size=(m,2*d)),mode='reduced')[0]
            U=Q[:,:d]
            s=rng.uniform(0,.49,d)
            V=(U*s+Q[:,d:]*np.sqrt(1.-s*s))@qr(rng.normal(size=(d,d)))[0]
            T=np.column_stack((U,V))
            A=solve(T.T@T,T.T)
            C1=U@A[:d];C2=V@A[d:]
            x=(C1*C2).sum()-np.diag(C1)@np.diag(C2)
            v=svd(U.T@V,compute_uv=False)
            y=-(v*v/(1.-v*v)).sum()-np.diag(C1)@np.diag(C2)
            err=max(err,abs(x-y));count+=1
    assert err<2e-12
    print('mixed-shift trace identity',count,'cases max error %.3g'%err)

def gausscheck():
    # For A and B independent, Pr{|A+B|>t,|A-B|<=t} is an integral over B.
    count=0
    worst=0.
    for r in [0.,.2,.7,.95,.999,.99999,.99999999,1.]:
        a,b=np.sqrt((1+r)/2),np.sqrt((1-r)/2)
        for t in [0.,.05,.2,.7,1.2,2.5,4.]:
            if b==0:
                assert a==1
            else:
                def conditional(z):
                    q=b*z
                    return 2*norm.pdf(z)*(norm.cdf((q+t)/a)-norm.cdf(abs(q-t)/a))
                value=quad(conditional,0.,12.,points=[t/b] if t/b<12 else [],epsabs=1e-14)[0]
                bound=4*norm.pdf(0)/a*b*np.sqrt(2/np.pi)
                worst=max(worst,value/bound)
                assert -1e-13<=value<=bound+1e-12
            count+=1
    print('Gaussian deletion cases including exact correlation',count,'max ratio %.6f'%worst)

if __name__=='__main__':
    matchcheck();checkties();gausscheck();shifts()
