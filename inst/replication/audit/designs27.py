"""Replay all Setting II design matrices from archived trial keys. No responses generated."""
import sys,os,csv,gzip
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'simulation'))
from mod_size import group_sizes,np
import regression as reg
from setting_ii import ARCHIVE
keys=set()
groups=0;hmax=0.;smin=1.e99;changed=0;tested=0
with gzip.open(root/'simulation'/ARCHIVE,'rt') as h:
    table=csv.reader(h);next(table)
    for row in table:
        k,n,p,c,r=key=tuple(map(int,row[:5]))
        assert key not in keys
        keys.add(key)
        W=np.random.default_rng([261224052,k,n,p,c,r]).standard_normal((n,2))
        start=0
        sizes=group_sizes(k,n)
        for m in sizes:
            V=W[start:start+m]
            Q,R=np.linalg.qr(V,mode='reduced')
            small=np.linalg.svd(R,compute_uv=False)[-1]
            smin=min(smin,small/np.sqrt(m))
            hmax=max(hmax,(Q*Q).sum(1).max())
            start+=m;groups+=1
        if r in (0,1,999,1000,4999):
            X,E=reg.sample((k,n,p,c),r)
            assert np.array_equal(W,X)
            old=reg.ols(X,E,sizes)
            j=0
            for m in sizes:
                s=slice(j,j+m)
                old[s]/=np.sqrt(1-reg.leverage(X[s])[:,None])
                j+=m
            new=reg.residuals(X,E,sizes)
            changed+=int(not np.array_equal(new,old));tested+=1
assert len(keys)==80000 and changed==0 and hmax<1.-1.e-10 and smin>.01
print(f'Designs {len(keys)}, groups {groups}, min normalized singular value {smin:.8f}, max leverage {hmax:.8f}')
print(f'Original and revised residuals on {tested} trial keys: {changed} nonidentical arrays')
