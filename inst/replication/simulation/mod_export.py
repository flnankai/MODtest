"""Reconstruct the direct-comparison MOD archives after complete simulation runs."""
from mod_power import ALL, js, GRID
from mod_size import MAIN, SMALL, GRIDS, R, csv, Path
from collections import Counter
import gzip

def read_batches(folder,keys):
    found=set()
    for file in sorted(Path(folder).glob('*.csv')):
        with file.open() as f:
            for row in csv.reader(f):
                key=tuple(map(int,row[:keys]))
                assert key not in found
                found.add(key)
                yield key,row[keys:]

def build():
    totals=Counter()
    with gzip.open('replications.csv.gz','wt',newline='') as f:
        w=csv.writer(f)
        w.writerow('K n p xi rep MOD constant_rows factor reject draws_used exceedances_at_stop'.split())
        for (k,n,p,j,r),rest in read_batches('runs',5):
            t,keep,tri,y,draws,hits=rest
            assert 0<=r<R
            label='signed_rows' if k==2 else ('cholesky' if int(tri) else 'spectral')
            w.writerow([k,n,p,GRIDS[j],r+1,t,n-int(keep),label,y,draws,hits])
            totals[k,n,p,0,0,j]+=int(y)
    with gzip.open('power_replications.csv.gz','wt',newline='') as f:
        w=csv.writer(f)
        w.writerow('K n p case parameter xi replicate MOD constant_rows reject method used hits proposals'.split())
        for (k,n,p,c,code,j,r),rest in read_batches('runs_power',7):
            assert 0<=r<R
            w.writerow([k,n,p,c,code/1000,GRIDS[j],r+1,*rest])
            totals[k,n,p,c,code,j]+=int(rest[2])
    assert len(totals)==215
    with open('MOD_Kim_Gamma.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('case index parameter rejections power'.split())
        for c,grid in GRID.items():
            for i,a in enumerate(grid):
                v=totals[6,300,50,c if i else 0,round(1000*a) if i else 0,0]
                w.writerow([c,i,a,v,v/R])

if __name__=='__main__':
    assert len(list(Path('runs').glob('*.csv')))==216, 'Complete the null runs first'
    assert len(list(Path('runs_power').glob('*.csv')))==650, 'Complete the power runs first'
    build()
