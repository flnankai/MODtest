"""Small exhaustive checks for the empirical row geometry and the Monte Carlo rank."""
from itertools import combinations, product
from fractions import Fraction
import numpy as np

def graph_check(n):
    pairs=list(combinations(range(n),2))
    counts=[0,0]
    worst=0.0
    for z in product([0,1],repeat=len(pairs)):
        a=np.zeros((n,n),dtype=float)
        for (i,j),x in zip(pairs,z):
            a[i,j]=a[j,i]=x
        q=a.mean(axis=1)*n/(n-1)
        v=q*(1-q)
        valid=v>0
        b=(a-q[:,None])*(1-np.eye(n))
        b[valid,:] /= np.sqrt((n-1)*v[valid,None])
        b[~valid,:]=0
        gram=np.diag(valid.astype(float))
        for i,j in pairs:
            counts[int(valid[i] and valid[j])]+=1
            if not (valid[i] and valid[j]):continue
            common=sum(a[i,k]*a[j,k] for k in range(n) if k!=i and k!=j)/(n-2)
            gram[i,j]=gram[j,i]=((n-2)*common-n*q[i]*q[j]+a[i,j]*(q[i]+q[j]))/((n-1)*np.sqrt(v[i]*v[j]))
        worst=max(worst,float(np.max(np.abs(gram-b@b.T))))
    print('graphs',2**len(pairs),'pairs with zero row',counts[0],'other pairs',counts[1],'max error',worst)
    assert worst<2e-14

def rank_check():
    checks=0
    tied=0
    for B in range(1,10):
        for sample in combinations_with_repetition(B):
            for alpha in (Fraction(1,20),Fraction(1,5),Fraction(1,3),Fraction(1,2),Fraction(4,5)):
                j=int(B*alpha)
                k=B-j
                for observed in (0,1,2,3):
                    ge=sum(x>=observed for x in sample)
                    assert (observed>sample[k-1])==(ge<=j)
                    checks+=1
                    tied+=observed in sample
    print('rank checks',checks,'including ties',tied)
    print('B=9999, alpha=0.05, limiting rejection probability',Fraction(1+9999//20,10000))

def combinations_with_repetition(B):
    # Each count triple appears once, including point masses.
    for a in range(B+1):
        for b in range(B-a+1):
            yield (0,)*a+(1,)*b+(2,)*(B-a-b)

if __name__=='__main__':
    graph_check(5)
    rank_check()
