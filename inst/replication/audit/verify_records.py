"""Reconstruct all simulation proportions from the four archived trial logs."""
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
import csv
import gzip
import sys
ROOT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
folder=ROOT/'simulation'
def read(name):
    f=folder/name
    opener=gzip.open if name.endswith('.gz') else open
    with opener(f,'rt',encoding='utf-8-sig',newline='') as stream:
        yield from csv.DictReader(stream)
def verify(test,where):
    if not test:
        raise ValueError(where)
def identifiers(r):
    return int(r['K']),int(r['n']),int(r['p']),int(r.get('case','0'))
def key(r):
    return identifiers(r)+(float(r.get('parameter','0')),float(r['xi']))
def register(archive,design,rep,size):
    if design not in archive:
        archive[design]=bytearray(size)
    a=archive[design]
    verify(0<=rep<len(a) and not a[rep],(design,rep))
    a[rep]=1
def complete(archive):
    for design,reps in archive.items():
        verify(all(reps),('missing rep',design))
    return sum(map(len,archive.values()))
def totals():
    full={key(r):r for r in read('JBES_MOD_CA_MOD_v9.csv')}
    verify(len(full)==215,'215 design keys')
    seen={}
    hits=Counter()
    for logfile in ['replications.csv.gz','power_replications.csv.gz']:
        for r in read(logfile):
            design=key(r)
            rep=int(r.get('rep',r.get('replicate')))-1
            register(seen,design,rep,1000)
            verify(r['reject'] in ['0','1'],(design,rep))
            hits[design]+=int(r['reject'])
    verify(full.keys()==seen.keys(),'MOD design mismatch')
    rows=complete(seen)
    for k,r in full.items():
        verify(hits[k]==int(r['MOD_count'])==1000*Decimal(r['MOD_Gamma']),('MOD',k))
    print('MOD',rows,'trial records,',len(seen),'designs')
    seen={}
    finite=Counter()
    gumbel=Counter()
    for r in read('CA_trials_v9.csv.gz'):
        design=key(r)
        rep=int(r['replicate'])
        register(seen,design,rep,1000)
        verify(all(r[f] in ['0','1'] for f in ('reject','reject_gumbel')),(design,rep))
        finite[design]+=int(r['reject'])
        gumbel[design]+=int(r['reject_gumbel'])
    verify(full.keys()==seen.keys(),'CA-MOD design mismatch')
    rows+=complete(seen)
    for k,r in full.items():
        verify(finite[k]==int(r['CA_finite_count'])==1000*Decimal(r['CA_MOD_finite']),('finite',k))
        verify(gumbel[k]==int(r['CA_Gumbel_count'])==1000*Decimal(r['CA_MOD_Gumbel']),('Gumbel',k))
    print('CA-MOD',sum(map(len,seen.values())),'trial records,',len(seen),'designs, two cutoffs')
    primary={identifiers(r):r for r in read('Setting_II.csv')}
    extra={identifiers(r):r for r in read('Setting_II_highdim.csv')}
    verify(len(primary)==64 and len(extra)==4 and extra.keys()<=primary.keys(),'Setting II design keys')
    counts=defaultdict(Counter)
    seen={}
    for r in read('setting_ii_trials.csv.gz'):
        design=identifiers(r)
        rep=int(r['rep'])
        register(seen,design,rep,5000 if design in extra else 1000)
        decisions={}
        for m in ['EC','GEC','WEC','MMCM','GLP']:
            pv=r['p_'+m]
            if not pv:
                verify(design[0]==6 and m in ('EC','GEC','WEC'),(m,design,rep))
                continue
            verify(0<=float(pv)<=1,(m,design,rep))
            decisions[m]=int(float(pv)<.05)
        for m,field in [('MOD','MOD_reject'),('CA-MOD','CA_finite_reject'),('CA-MOD_Gumbel','CA_Gumbel_reject')]:
            verify(r[field] in ['0','1'],(m,design,rep))
            decisions[m]=int(r[field])
        if rep<1000:
            counts[design,1000].update(decisions)
        if design in extra:
            counts[design,5000].update(decisions)
    verify(primary.keys()==seen.keys(),'Setting II design mismatch')
    rows+=complete(seen)
    for size,table in ((1000,primary),(5000,extra)):
        for design,r in table.items():
            verify(size==int(r['reps']),design)
            for method,h in counts[design,size].items():
                if method=='CA-MOD_Gumbel' and (size>1000 or design[3]):
                    continue
                verify(h==size*Decimal(r[method]),(method,design,size,h,r[method]))
    print('Setting II',sum(map(len,seen.values())),'trial records,',len(primary),'designs and',len(extra),'expanded null designs')
    print('Total',rows,'trial records. All rejection frequencies agree.')
if __name__=='__main__':
    totals()
