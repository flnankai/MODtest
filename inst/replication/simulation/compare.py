"""Recompute both CA-MOD cutoffs and align the paired experiments."""
from collections import defaultdict
from statistics import NormalDist
import csv,gzip,math
from functools import lru_cache

def rows(path):
    opener=gzip.open if path.endswith('.gz') else open
    with opener(path,'rt',newline='') as f:yield from csv.DictReader(f)
def key(d):
    return (int(d['K']),int(d['n']),int(d['p']),int(d.get('case',0)),
            float(d.get('parameter',0)),float(d['xi']))
@lru_cache(None)
def cut(n,m):
    L=math.log(n)
    return (NormalDist().inv_cdf((1+.95**(1/max(1,m)))/2)**2,
            2*L-math.log(L)-math.log(math.pi)-2*math.log(-math.log(.95)))
def design(k):
    K,n,p,c,a,q=k
    # Historical design ID for the low-dimensional rows of Table S.6.
    if p<50:return 'S.5'
    if c==4:return 'Contamination'
    if c>0 and a!={2:[0,2,.8,45],6:[0,2.6,1,30]}[K][c]:return 'Kim'
    return ('IA' if K==2 else 'IB')+(' median' if q==.5 else ' quartile')
def verify():
    matched={}
    for path in ['replications.csv.gz','power_replications.csv.gz']:
        for d in rows(path):
            k=(key(d),int(d.get('rep',d.get('replicate')))-1)
            assert k not in matched
            matched[k]=(int(d['constant_rows']),int(d['reject']))
    assert len(matched)==215000
    totals=defaultdict(lambda:[0,0,0,0])
    for d in rows('CA_trials_v9.csv.gz'):
        k=key(d);r=int(d['replicate'])
        z,y=matched.pop((k,r))
        assert int(d['zero_rows'])==z and 0<=r<1000
        f,g=cut(k[1],int(d['contrasts']))
        t=float(d['statistic']);a,b=int(t>f),int(t>g)
        assert a==int(d['reject']) and b==int(d['reject_gumbel'])
        for j,v in enumerate([1,y,a,b]):totals[k][j]+=v
    assert not matched and len(totals)==215
    for d in rows('CA_MOD_v9.csv'):
        n,y,a,b=totals[key(d)]
        assert n==int(d['reps'])==1000 and a==int(d['rejections']) and b==int(d['gumbel_count'])
        assert a/n==float(d['rate']) and b/n==float(d['gumbel_rate'])
    for name,j in [('CA_Kim_v9.csv',2),('MOD_Kim_Gamma.csv',1)]:
        for row in rows(name):
            c=int(row['case']) if int(row['index']) else 0
            a=float(row['parameter']) if c else 0
            assert totals[6,300,50,c,a,.5][j]==int(row['rejections'])
    with open('JBES_MOD_CA_MOD_v9.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('design K n p case parameter xi metric reps MOD_Gamma CA_MOD_finite CA_MOD_Gumbel MOD_count CA_finite_count CA_Gumbel_count'.split())
        for k in sorted(totals):
            n,y,a,b=totals[k]
            w.writerow([design(k),*k,'power' if k[3] else 'size',n,*[f'{v/n:.3f}' for v in (y,a,b)],y,a,b])
    print('Verified 215000 paired experiments, 430000 CA-MOD decisions and both plotted series.')
if __name__=='__main__':verify()
