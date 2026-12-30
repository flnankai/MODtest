"""Exact checks of the local MOD scale for every admissible row, n = 4,...,28.

One center label is fixed. Its group has size k and it has d neighbors.
The remaining group sizes enter the formulas only through their sum n-k.
All moments below use the exact hypergeometric mass and Fraction arithmetic.
"""
from fractions import Fraction as F
from math import comb

def verify():
    rows=constant=mass_terms=0
    for n in range(4,29):
        N=n-1
        for k in range(2,n-1):
            a=F(1,k-1)+F(1,n-k)
            pi=F(k,n)
            for d in range(N+1):
                rows+=1
                q=F(d,N)
                s2=(1+F(1,n))*q*(1-q)
                # Ordered pairs of centered indicators, excluding the diagonal.
                off=d*(d-1)*(1-q)**2+(N-d)*(N-d-1)*q**2-2*d*(N-d)*q*(1-q)
                assert q*(1-q)-off/F(n*N)==s2
                weight=mu=moment=0
                for w in range(max(0,d-(n-k)),min(d,k-1)+1):
                    prob=F(comb(d,w)*comb(N-d,k-1-w),comb(N,k-1))
                    dif=F(d-w,n-k)-F(w,k-1)
                    assert dif==-a*(w-(k-1)*q)
                    weight+=prob
                    mu+=prob*dif
                    moment+=prob*dif**2
                    if s2:
                        score2=(w-(k-1)*q)**2/(N*q*(1-q)*pi*(1-pi))
                        assert dif**2/(a*s2)==N*a*pi*(1-pi)/(1+F(1,n))*score2
                    mass_terms+=1
                assert weight==1 and mu==0
                assert moment==a*F(n-1,n-2)*q*(1-q)
                if moment:
                    assert a*s2/moment==1-F(2,n*(n-1))
                else:
                    assert s2==0 and d in (0,N)
                    constant+=1
    print('Exact checks passed for n=4,...,28, all group sizes 2<=k<=n-2, all degrees 0<=d<=n-1.')
    print('Row configurations',rows,'including constant rows',constant)
    print('Hypergeometric support points',mass_terms)
    print('Scaled cross product, zero mean, variance, scale ratio and squared score identity all exact.')

if __name__=='__main__':
    verify()
