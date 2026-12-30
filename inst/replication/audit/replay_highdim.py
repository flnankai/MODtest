"""Rebuild every Table S.9 data set and both proposed tests. Run with python3 -B replay_highdim.py [workers]."""
import os,sys,csv,gzip,math
from pathlib import Path
from multiprocessing import Pool
from time import monotonic
os.environ.pop('CA_ARCHIVE',None)
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'simulation'))
import regression as reg
from mod_size import np
from scipy.spatial.distance import pdist,squareform
from scipy.special import ndtri
def task(items):
    ans=[]
    for inp in items:
        k,n,p,c,rep=map(int,inp[:5]); d=(k,n,p,c); ns=[n//3,2*n//3]
        w,e=reg.sample(d,rep)
        pieces=[]
        for ids in (slice(None,n//3),slice(n//3,None)):
            Q=np.linalg.qr(w[ids],mode='reduced')[0]
            h=(Q*Q).sum(1)
            pieces.append((e[ids]-Q@(Q.T@e[ids]))/np.sqrt(1-h[:,None]))
        R=np.vstack(pieces)
        sdist=pdist(R,'sqeuclidean')
        rank=(len(sdist)-1)//2
        tau2=np.partition(sdist,rank)[rank]
        A=squareform(sdist<=tau2)
        assert A.sum()==2*(rank+1)
        out=reg.one(d,rep,ns,np.tril_indices(n,-1))
        assert abs(math.sqrt(tau2)-out[5])<1e-9
        own=np.repeat([0,1],ns)
        within=(A & (own[:,None]==own)).sum(1)
        deg=A.sum(1); prop=deg/(n-1); ng=np.array(ns)[own]
        err=(deg-within)/(n-ng)-within/(ng-1)
        var=prop*(1-prop)*(1+1/n)*(1/(n-ng)+1/(ng-1))
        mod=np.divide(err**2,var,out=np.zeros(n),where=var>0).max()
        assert abs(mod-out[6])<1.e-10
        assert (out[8],out[15],out[16])==tuple(map(int,(inp[8],inp[15],inp[16]))), (d,rep,out,inp)
        assert out[15]==int(out[13]>ndtri(-.5*math.expm1(math.log(.95)/out[14]))**2)
        ans.append(out)
    return ans
def main():
    with gzip.open(root/'simulation/setting_ii_trials.csv.gz','rt') as f:
        r=csv.reader(f); next(r)
        data=[a for a in r if a[0]=='2' and a[2] in ('100','200') and a[3]=='0']
    assert len(data)==len({tuple(a[:5]) for a in data})==20000
    with Pool(int(sys.argv[1]) if len(sys.argv)>1 else 2) as pool:
        rows=[]
        for batch in pool.imap_unordered(task,[data[j:j+25] for j in range(0,len(data),25)]):
            rows+=batch
            if len(rows)%1000==0:print('checked',len(rows),file=sys.stderr,flush=True)
    with gzip.open(Path(__file__).with_name('S9_replay.csv.gz'),'wt',newline='') as f:
        writer=csv.writer(f);writer.writerow(reg.HEADER);writer.writerows(sorted(rows))
    for d in sorted({a[:4] for a in rows}):
        cell=[a for a in rows if a[:4]==d]
        assert len(cell)==5000
        print(d,len(cell),'MOD, CA finite, CA Gumbel',*[sum(a[i] for a in cell)/len(cell) for i in (8,15,16)])
    print('Checked all 20000 thresholds and MOD maxima against QR projections of the errors.')
    print('All 60000 recorded rejection decisions reproduced. The competing methods were not resimulated.')
if __name__=='__main__':main()
