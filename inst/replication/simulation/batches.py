from setting_ii import *
import os, time, traceback
def run_chunk(z):
    d,a,c=z
    out=folder/('_'.join(map(str,(*d,a)))+'.csv')
    if out.exists():return 0
    try:
        rows=batch(z)
        for row in rows:decisions(row)
        with out.with_suffix('.tmp').open('w') as f:csv.writer(f).writerows(rows)
        out.with_suffix('.tmp').replace(out)
        return len(rows)
    except Exception:
        traceback.print_exc()
        print('ERROR',z,flush=True);return 0
if __name__=="__main__":
    folder=Path(sys.argv[1]);folder.mkdir(exist_ok=True,parents=True)
    jobs=[(d,a,25) for a in range(0,5000,25) for d in reg.SETTINGS if a<1000 or d in EXTRA]
    t=time.time()
    if len(sys.argv)>2 and int(sys.argv[2])>0:
        with Pool(int(sys.argv[2])) as pool:
            for i,c in enumerate(pool.imap_unordered(run_chunk,jobs)):
                if i%20==19:print(i+1,'/3200',round(time.time()-t,2),flush=True)
    with gzip.open(HERE/ARCHIVE,'wt') as f:
        cw=csv.writer(f);cw.writerow(HEADER)
        for p in sorted(folder.glob('*.csv')):
            with p.open() as r:cw.writerows(csv.reader(r))
    summarize(HERE,True)
