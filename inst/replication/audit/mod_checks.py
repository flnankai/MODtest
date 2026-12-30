import csv,gzip,math,sys
from collections import Counter
from pathlib import Path
d=Path(__file__).resolve().parents[1] / 'simulation'
sys.path.insert(0,str(d))
for name in ['replications','power_replications','setting_ii_trials']:
 C=Counter()
 with gzip.open(d/(name+'.csv.gz'),'rt') as src:
  for r in csv.DictReader(src):
   if not r['MOD']:
    C['no-counts']+=1
    continue
   m=int(r['n'])-int(r['constant_rows'])
   t=math.sqrt(float(r['MOD']))
   rejected=int(r['reject'] if 'reject' in r else r['MOD_reject'])
   if name=='replications':
    mode='simple'
    used,hits,M=int(r['draws_used']),int(r['exceedances_at_stop']),0
   else:
    mode=r['method'] if 'method' in r else r['algorithm']
    used,hits,M=int(r['used'] if 'used' in r else r['simulated']),int(r['hits']),int(r['proposals'])
    cap=m*math.erfc(t/math.sqrt(2))
    assert mode==('constant' if m==0 else 'direct' if cap>.14 else 'bound' if M<500 else 'thinned'),r
   if mode=='bound':
    assert used==0 and hits==-1 and 0<=M<500 and rejected==1
   elif mode=='constant':
    assert hits==9999 and rejected==0 and t==0
   else:
    limit=9999 if mode in ('simple','direct') else M
    assert 0<=hits<=used<=limit<=9999
    assert used==limit or (hits>=500 and used%256==0)
    assert rejected==int(hits<500)
   C[mode]+=1
 print(name,sum(C.values()),C)
import mod_size as ms
from mod_size import np
from mod_power import decide
rng=np.random.default_rng(17)
maxerr=0
for k in (2,6):
 for n in (12,24,48):
  sz=ms.group_sizes(k,n)
  g=np.repeat(np.arange(k),sz)
  for mode in ('random','singular','zero'):
   if mode=='random':
    A=rng.random((n,n))<.28
   elif mode=='singular':
    A=g[:,None]!=g[None,:]
   else:
    A=rng.random((n,n))<.5
    A[:,0]=False
    A[:,1]=False
   A=np.tril(A,-1)
   A=A|A.T
   T,b,keep=ms.construct(A,sz)
   F,tri=ms.gaussian_factor(b,keep,sz)
   F=F[keep] if k==2 else np.tril(F) if tri else F
   pi=np.asarray(sz)/n
   U=(np.eye(k)-pi[:,None])*np.sqrt(pi)[None,:]/np.sqrt(pi*(1-pi))[:,None]
   C=U[g[keep]]
   target=(C@C.T)*(b[keep]@b[keep].T)
   err=np.max(np.abs(F@F.T-target))
   maxerr=max(maxerr,err)
   assert err<1e-9
print("Maximum covariance error, 18 graphs",maxerr)
