"""Enumerate group allocations to check CA-MOD centering at empirical thresholds.

Run with Python 3 and NumPy. No manuscript inputs or regenerated tables are used.
Independent of the production score function. Counts are comparisons, not
independent replications.
"""
from itertools import combinations
from collections import Counter
import numpy as np

def allocations(index, sizes, g, k=0):
    if k == len(sizes) - 1:
        g[list(index)]=k
        yield g.copy()
        return
    for c in combinations(sorted(index), sizes[k]):
        g[list(c)]=k
        yield from allocations(index-set(c),sizes,g,k+1)

def check():
    rng=np.random.default_rng(2026122921)
    counts=Counter()
    worst=Counter()
    def verify(name, x, y):
        err=float(np.max(np.abs(x-y)))
        assert err<2.e-13,(name,err)
        worst[name]=max(worst[name],err)
    for sizes in [(2,4),(3,5),(2,3,4)]:
        n=sum(sizes); K=len(sizes)
        b=int(np.ceil(K*np.log(n))); N=n-1
        g=np.array(list(allocations(set(range(n)),sizes,np.empty(n,int))))
        J=np.eye(K)[g]
        pi=np.array(sizes)/n
        counts['assignments']+=len(g)
        # Integer coordinates allow exact ties at the empirical quantiles.
        x=rng.integers(-2,3,(n,3))
        r=((x[:,None,:]-x[None,:,:])**2).sum(axis=2)
        tie=rng.standard_normal(n)
        dist=np.sort(r[np.triu_indices(n,1)])
        for q0 in [.25,.50,.75,1.]:
            t=dist[int(np.ceil(q0*len(dist)))-1]
            A=(r<=t).astype(float); np.fill_diagonal(A,0.)
            degree=A.sum(1); q=degree/N
            norm=np.sqrt(N*q*(1.-q))
            B=(A-q[:,None])*(1.-np.eye(n))
            B/=np.where(norm>0,norm,1.)[:,None]
            Bc=B-B.mean(axis=0)
            order=np.lexsort((tie,r.mean(1),degree))
            W=(pi-J)/np.sqrt(pi*(1.-pi))
            counts['graphs']+=1
            counts['tied quantiles']+=int(np.count_nonzero(dist==t)>1)
            counts['constant rows']+=np.count_nonzero(norm==0)
            for k,nk in enumerate(sizes):
                z=(degree*((nk-1.)/N) - J[:,:,k]@A.T)
                z/=np.where(norm>0,norm*np.sqrt(pi[k]*(1.-pi[k])),1.)[None,:]
                z[:,norm==0]=0.
                centered=z-(z*J[:,:,k]).sum(axis=1,keepdims=True)/nk
                w=W[:,:,k]
                rstar=-np.sqrt(pi[k]*(1-pi[k]))/nk*((w@B.T)*w).sum(1)
                verify("mean of centering remainder",rstar.mean(),0.)
                proxy=w@Bc.T
                for m in range(len(g)):
                    for start in range(0,n,b):
                        block=order[start:start+b]
                        cell=block[g[m,block]==k]
                        d=len(cell)
                        if d==0:continue
                        counts['selected means']+=1
                        verify("mean shift", (centered[m,cell]-proxy[m,cell]).sum()/np.sqrt(d), -np.sqrt(d)*rstar[m])
                        for h in range(1,d):
                            counts['selected contrasts']+=1
                            hlen=2*np.sqrt(h/(h+1))
                            base=cell[:h];last=cell[h]
                            den=max(hlen/(2*np.sqrt(np.log(n))),
                                    hlen/2*np.linalg.norm(Bc[last]-Bc[base].mean(axis=0)))
                            verify("scaled contrast",hlen/2*(centered[m,last]-centered[m,base].mean())/den,
                                   hlen/2*(proxy[m,last]-proxy[m,base].mean())/den)
    for k,v in counts.items(): print(k, v)
    for k,v in worst.items(): print(k, 'maximum absolute error %.3g'%v)

if __name__=='__main__':check()
