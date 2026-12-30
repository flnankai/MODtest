"""Section S.1. Returns and leverage-adjusted residuals for the 50 fixed SSE 50 constituents."""
from pathlib import Path
import sys, os, zipfile, csv, datetime as dt
from xml.etree import ElementTree as et
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
import numpy as np
from scipy.spatial.distance import pdist,squareform
base=Path(__file__).resolve().parent
out=base/'output'
out.mkdir(exist_ok=True)
def load(path):
    with zipfile.ZipFile(path) as z:
        s=[''.join(t.itertext()) for t in et.fromstring(z.read('xl/sharedStrings.xml'))]
        def sheet(j):
            rows=et.fromstring(z.read(f'xl/worksheets/sheet{j}.xml')).find('{*}sheetData')
            return [[s[int(c.findtext('{*}v'))] if c.get('t')=='s' else float(c.findtext('{*}v')) for c in r] for r in rows]
        a,b=sheet(1),sheet(2)[1:]
    assert a[0][3:]==[r[1] for r in b] and len(set(r[0] for r in b))==1000
    dates=[dt.date.fromisoformat(r[0]) if isinstance(r[0],str) else dt.date(1899,12,30)+dt.timedelta(days=r[0]) for r in a[1:]]
    group=np.array([int(r[1])-1 for r in a[1:]])
    assert np.array_equal(group,[d.weekday() for d in dates]) and sorted(set(dates))==dates
    market=np.array([r[2] for r in a[1:]])
    X=np.array([[np.nan if v=='--' else v for v in r[3:]] for r in a[1:]])
    assert X.shape==(243,1000) and np.isnan(X).sum()==769 and np.isfinite(market).all()
    assert np.all(np.diff([r[2] for r in b])<=0)
    return dates,group,market,X,b
sys.path.insert(0,str(base.parent/'simulation'))
from mod_size import get_graph
import argparse
arg=argparse.ArgumentParser()
arg.add_argument("xlsx")
opt=arg.parse_args()
dates,day,mkt,X,meta=load(opt.xlsx)
roster=[r.strip()+'.SH' for r in (base/'sse50_20191231.txt').read_text().splitlines() if r.strip()]
assert len(set(roster))==len(roster)==50
seen={r[0]:j for j,r in enumerate(meta)}
assert set(roster)-seen.keys()=={'600837.SH','601989.SH'}
with open(base/'returns_2020_extra.csv',encoding='utf-8-sig') as f:
    ext=list(csv.DictReader(f))
assert [str(d) for d in dates]==[r['date'] for r in ext]
for stock,name in [('600837.SH','海通证券'),('601989.SH','中国重工')]:
    seen[stock]=len(meta)
    meta.append([stock,name,''])
    X=np.column_stack([X,[float(r[stock]) for r in ext]])
idx=np.asarray(sorted(seen[s] for s in roster))
panel=X[:,idx].copy()
missing=np.argwhere(np.isnan(panel))
expected={('2020-06-09','601111.SH'),('2020-07-30','600690.SH'),
          ('2020-07-31','600690.SH'),('2020-09-30','600547.SH')}
observed={(str(dates[j]),meta[idx[i]][0]) for j,i in missing}
assert panel.shape==(243,50) and len(missing)==4 and observed==expected
with open(out/'treatment.csv','w',encoding='utf-8-sig',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['交易日','星期','股票代码','股票名称','原始标记','处理'])
    for j,i in missing:
        writer.writerow([dates[j],day[j]+1,*meta[idx[i]][:2],'--','填为0'])
Y=panel.copy()
Y[np.isnan(panel)]=0.0
observed_values=np.isfinite(panel)
assert observed_values.sum()==12146 and np.array_equal(Y[observed_values],panel[observed_values])
assert (Y[~observed_values]==0).all()
n=len(day)
assert np.isfinite(Y).all() and Y.shape==(243,50)
assert np.array_equal(np.bincount(day),[48,49,50,49,47])
print(Y.shape,np.bincount(day),sorted(observed),flush=True)
ix=np.argsort(day,kind='stable');g=day[ix]; ns=np.bincount(g);K=len(ns)
# A separate stock intercept and market loading are fitted for each weekday.
# Only the deviation from the fitted intercept receives a leverage correction.
E=np.empty_like(Y);h=np.zeros(n);r=np.zeros(K)
for k in range(K):
    take=day==k
    w=mkt[take]; x=Y[take]; m=len(w); z=w-w.mean()
    G=z@z
    if G<=0:
        raise ValueError('The weekday design has no market variation')
    beta=(z@x)/G
    alpha=x.mean(axis=0)-beta*w.mean()
    u=x-alpha[None,:]-np.outer(w,beta)
    h[take]=1./m+z*z/G
    r[k]=1./m+w.mean()**2/G
    assert h[take].max()<1 and 0<=r[k]<1
    E[take]=alpha[None,:]+np.sqrt((1-r[k])/(1-h[take,None]))*u
    # Verify the equivalent full-design OLS expression using QR.
    V=np.column_stack((np.ones(m),w))
    Q,R=np.linalg.qr(V)
    L=np.linalg.solve(R,Q.T)
    v=L[0]; P=np.eye(m)-Q@Q.T
    F=v[None,:]+np.sqrt((1-v@v)/P.diagonal())[:,None]*P
    assert np.max(abs(F.sum(1)-1))<1.e-12 and np.max(abs(F@w))<1.e-12
    assert np.max(abs((F*F).sum(1)-1))<1.e-12
    assert abs(v@v-r[k])<1.e-12 and np.max(abs((Q*Q).sum(1)-h[take]))<1.e-12
    assert np.max(abs(F@x-E[take]))<1.e-10
if __name__=='__main__':
    with open(out/'stocks.csv','w',encoding='utf-8-sig',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['样本序号','原表市值排名','股票代码','股票简称','2019年末市值（亿元）'])
        writer.writerows([[j+1,i+1 if i<1000 else "",*meta[i]] for j,i in enumerate(idx)])
    archive=dict(dates=[d.isoformat() for d in dates],weekday=day,leverage=h,intercept_var_factor=r,p=Y.shape[1])
    for mode,values in [('raw',Y),('adjusted',E)]:
        # Store upper triangles in chronological order. No individual return series are needed to replay the tests.
        distances=pdist(values)
        assert distances.size==29403
        D=squareform(distances)[np.ix_(ix,ix)]
        A=D<=np.median(distances)
        np.fill_diagonal(A,False)
        assert np.array_equal(A,get_graph(values[ix],np.tril_indices(n,-1),0))
        scale=np.linalg.norm(values,axis=1)
        archive[mode]=distances
        archive[mode+'_corr']=np.corrcoef(scale[1:],scale[:-1])[0,1]
    np.savez_compressed(base/'distances.npz',**archive)
