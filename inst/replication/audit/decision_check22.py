"""Cross-check S.9 replays and both CA-MOD thresholds without regenerating samples."""
from pathlib import Path
import gzip, csv, math
from statistics import NormalDist
from collections import Counter
base=Path(__file__).parent
def rows(p):
    with gzip.open(p,'rt') as f:
        for a in csv.reader(f):
            if a[0]=='2' and a[2] in ('100','200') and a[3]=='0':
                yield tuple(map(int,a[:5])),a
orig=dict(rows(base.parent/'simulation/setting_ii_trials.csv.gz'))
new=dict(rows(base/'S9_replay.csv.gz'))
assert orig.keys()==new.keys() and len(orig)==20000
counts=Counter()
for key,r in new.items():
    v,m=float(r[13]),int(r[14])
    n=key[1]
    cf=NormalDist().inv_cdf(.5*(1+.95**(1/max(m,1))))**2
    cg=2*math.log(n)-math.log(math.log(n))-math.log(math.pi)-2*math.log(-math.log(.95))
    assert (int(v>cf),int(v>cg))==(int(r[15]),int(r[16]))
    for j in (8,15,16):
        assert int(r[j])==int(orig[key][j])
        counts[key[:4],j]+=int(r[j])
    counts[key[:4],0]+=1
for d in sorted(set(k[:4] for k in new)):
    assert counts[d,0]==5000
    print(d,counts[d,0],*[counts[d,j]/5000 for j in (8,15,16)])
print('20,000 matching trial keys, 60,000 matching decisions, 40,000 CA-MOD thresholds checked.')
