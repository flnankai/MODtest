from ca_mod import ALL,grid,GRID,GRIDS,Path,csv,math
import gzip
from collections import defaultdict
def export():
    cells=defaultdict(dict)
    for path in sorted(Path('ca_runs').glob('*.csv')):
        with path.open() as f:
            for row in csv.reader(f):
                k=tuple(map(int,row[:6]))
                r=int(row[6])
                v=float(row[7])
                m,s,g,z=map(int,row[8:])
                assert 0<m<k[1] and math.isfinite(v) and v>=0 and 0<=z<=k[1] and s in (0,1) and g in (0,1)
                assert r not in cells[k]
                cells[k][r]=(v,m,s,g,z)
    keys=[(*d,j) for d in ALL for j in grid(d)]
    assert len(keys)==len(cells)==215 and all(set(cells[k])==set(range(1000)) for k in keys)
    def count(k,i):return sum(a[i] for a in cells[k].values())
    with open('CA_MOD_v9.csv','w',newline='') as f,gzip.open('CA_trials_v9.csv.gz','wt',newline='') as g:
        w=csv.writer(f); u=csv.writer(g)
        w.writerow('K n p case parameter xi reps rejections rate gumbel_count gumbel_rate'.split())
        u.writerow('K n p case parameter xi replicate statistic contrasts reject reject_gumbel zero_rows'.split())
        for k in keys:
            x=(*k[:4],k[4]/1000,GRIDS[k[5]])
            a=count(k,2);b=count(k,3)
            w.writerow([*x,1000,a,a/1000,b,b/1000])
            for r in range(1000):u.writerow([*x,r,*cells[k][r]])
    with open('CA_Kim_v9.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('case index parameter rejections power'.split())
        for c in GRID:
            for i,p in enumerate(GRID[c]):
                k=(6,300,50,c if i else 0,round(p*1000) if i else 0,0)
                a=count(k,2)
                w.writerow([c,i,p,a,a/1000])
    print('All 215 cells and 215000 trial entries verified.')
if __name__=='__main__':export()
