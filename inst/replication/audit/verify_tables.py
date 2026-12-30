"""Check all reported frequencies in Tables 1-4 and S.1-S.9 against the archived CSVs.

Usage from audit/: python -B verify_tables.py [revision_directory]
Table 5 uses the empirical summary. The two Kim comparison series in the
supplementary figure use their own checks here, outside the table counts.
"""
from collections import Counter
from decimal import Decimal as D
from pathlib import Path
import csv
import re
import sys

ROOT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
SIM=ROOT/'simulation'

def check(test, context):
    if not test:
        raise AssertionError(context)

def load(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))

def source(pattern):
    names=list(ROOT.glob(pattern))
    check(len(names)==1, names)
    s=names[0].read_text(encoding='utf-8')
    return re.sub(r'(?<!\\)%[^\n]*','',s)

def table_bodies(tex):
    return re.findall(r'\\begin\{tabular\}(.*?)\\end\{tabular\}',tex,re.S)

def cells(body):
    # Colour groups can enclose either a row or one value.
    body=re.sub(r'\\(?:text)?color\{[^}]*\}', '',body)
    body=re.sub(r'\\(?:mbox|textbf|mathrm|mathbf|bfseries|hline|toprule|midrule|bottomrule)\b','',body)
    body=re.sub(r'[\$\{\}]','',body)
    for row in body.splitlines():
        if '&' not in row or 'multicolumn' in row:
            continue
        row=row.split(r'\\\\')[0].rstrip('\\').strip()
        yield [' '.join(t.split()) for t in row.split('&')]

def index(rows,fields):
    lookup={tuple(D(row[f]) for f in fields):row for row in rows}
    check(len(lookup)==len(rows),('duplicate keys',fields))
    return lookup

# Joint MOD and CA-MOD results include extra designs for Figure 1 and the
# contamination experiment. Check all archived CA cutoffs before subsetting.
keycols=('K','n','p','case','parameter','xi')
all_direct=index(load(SIM/'JBES_MOD_CA_MOD_v9.csv'),keycols)
ca=index(load(SIM/'CA_MOD_v9.csv'),keycols)
check(ca.keys()==all_direct.keys(), 'CA design keys')
for key,r in all_direct.items():
    c=ca[key]
    check(r['reps']==c['reps']=='1000',key)
    for rate,count in [('MOD_Gamma','MOD_count'),('CA_MOD_finite','CA_finite_count'),('CA_MOD_Gumbel','CA_Gumbel_count')]:
        check(D(r[rate])*1000==int(r[count]), (key,rate,count))
    for v,w in [('CA_MOD_finite','rate'),('CA_MOD_Gumbel','gumbel_rate'),('CA_finite_count','rejections'),('CA_Gumbel_count','gumbel_count')]:
        check(D(r[v])==D(c[w]), (key,v,w))
primary=[r for r in all_direct.values() if r['design'] not in ('Kim','Contamination')]
direct=index(primary,('K','n','p','case','xi'))
reg=index(load(SIM/'Setting_II.csv'),('K','n','p','case'))
extra=index(load(SIM/'Setting_II_highdim.csv'),('K','n','p','case'))
check((len(direct),len(reg),len(extra))==(198,64,4),'incomplete design grid')
for rows,nrep in [(reg,1000),(extra,5000)]:
    for key,r in rows.items():
        check(int(r['reps'])==nrep,key)

main=table_bodies(source('*_Anonymous_Red_v*.tex'))
supp=table_bodies(source('*Supplement_Red_v*.tex'))
check((len(main),len(supp))==(5,9),('tables found',len(main),len(supp)))
methods=['EC','GEC','WEC','MMCM','GLP','MOD','CA-MOD']
direct_cols={'MOD':'MOD_Gamma','CA-MOD':'CA_MOD_finite','Gumbel':'CA_MOD_Gumbel'}
totals=Counter()
verified=Counter()
missing=Counter()
seen=set()
errors=[]
transcribed={}
# Only printed values survive for these original competitors. The transcription
# contains the source file and line numbers, and is separate from trial results.
legacy_file=ROOT/'audit'/'submitted_comparisons.csv'
if not legacy_file.exists():
    legacy_file=Path(__file__).with_name('submitted_comparisons.csv')
if legacy_file.exists():
    for r in load(legacy_file):
        key=(r['table'],int(r['K']),int(r['n']),int(r['p']),int(r['case']),D('.50'),r['method'])
        check(key not in transcribed,key)
        transcribed[key]=D(r['printed_rate'])
    check(len(transcribed)==224,'legacy grid')

def record(tab,k,n,p,c,xi,method,value):
    ident=(tab,k,n,p,c,xi,method)
    check(ident not in seen, ('duplicate',ident))
    seen.add(ident)
    totals[tab]+=1
    check(re.fullmatch(r'[01]\.\d{3,4}',value) and 0<=D(value)<=1, (ident,value))
    if tab in ('4','S.6','S.7','S.8','S.9'):
        r=(extra if tab=='S.9' else reg)[k,n,p,c]
        reference=r['CA-MOD_Gumbel' if method=='Gumbel' else method]
    else:
        r=direct[k,n,p,c,xi]
        if method not in direct_cols:
            check(tab in ('1','2','3') and method in methods[:-2],ident)
            missing[tab,method]+=1
            if transcribed and D(value)!=transcribed[ident]:
                errors.append((ident,value,transcribed[ident]))
            return
        reference=r[direct_cols[method]]
    if not reference or D(value)!=D(reference):
        errors.append((ident,value,reference))
    else:
        verified[tab]+=1

def standard(tab,body,k,dims,nlist,cases,quartiles=False):
    rows=list(cells(body))
    header=rows.pop(0)
    check(header[-len(dims):]==[f'p={d}' for d in dims],(tab,header))
    pos=header.index('n')
    c=0
    n=None
    xi=D('0.5')
    for row in rows:
        check(len(row)==len(header),(tab,row))
        label=row[0] if pos else ''
        if 'Case' in label:
            c=int(re.search(r'Case\s*([123])',label)[1])
        if row[pos]:
            n=int(row[pos])
        if quartiles and row[pos+1]:
            xi=D(row[pos+1])
        name=row[-len(dims)-1]
        if name not in methods:
            raise ValueError((tab,name,row))
        if label=='Gumbel':
            check(name=='CA-MOD' and c==0 and xi==D('0.5'),(tab,row))
            name='Gumbel'
        check(n in nlist and c in cases and xi in [D('.25'),D('.5'),D('.75')],(tab,row))
        for p,val in zip(dims,row[-len(dims):]):
            record(tab,k,n,p,c,xi,name,val)

big=[50,100,200,500]
small=[25,50,100,200]
two=[150,300]
six=[300,600]
power=[1,2,3]
standard('1',main[0],2,big,two,[0])
standard('2',main[1],2,big,two,power)
standard('3',main[2],6,big,six,[0]+power)
standard('4',main[3],2,small,two,[0])
for j in range(4):
    standard(f'S.{j+1}',supp[j],2 if j<2 else 6,big,two if j<2 else six,power if j%2 else [0],True)
standard('S.5',supp[4],2,[2,5,10],two,[0])
standard('S.6',supp[5],2,small,two,power)
standard('S.7',supp[6],6,small,[600,900],[0]+power)
rows=list(cells(supp[7]))
check(rows.pop(0)==['K','n']+['p=25','50','100','200']*2,'S.8 header')
for row in rows:
    check(len(row)==10,('S.8',row))
    for i,v in enumerate(row[2:]):
        record('S.8',int(row[0]),int(row[1]),small[i%4],0,D('.5'),'CA-MOD' if i<4 else 'Gumbel',v)
rows=list(cells(supp[8]))
check(rows.pop(0)==['n','p']+methods,'S.9 header')
n=None
for row in rows:
    if row[0]:
        n=int(row[0])
    check(len(row)==9,('S.9',row))
    for name,v in zip(methods,row[2:]):
        record('S.9',2,n,int(row[1]),0,D('.5'),name,v)
expected=[56,168,128,56,56,144,56,144,12,168,128,32,28]
tabs=[str(i) for i in range(1,5)]+[f'S.{i}' for i in range(1,10)]
print('Table       entries  matched  no archived CSV  mismatches')
for tab,num in zip(tabs,expected):
    check(totals[tab]==num,(tab,totals[tab],num))
    count=sum(q for (t,method),q in missing.items() if t==tab)
    print(f'{tab:8s} {num:10d} {verified[tab]:8d} {count:16d} {num-verified[tab]-count:11d}')
print('Total',sum(totals.values()),sum(verified.values()),sum(missing.values()),len(errors))
for tab in ['1','2','3']:
    print('No original CSV for Table',tab,', '.join(f'{m} ({missing[tab,m]})' for m in methods if missing[tab,m]))
check(not errors, errors[:10])
check(sum(missing.values())==224,missing)
if transcribed:
    check(transcribed.keys()<=seen,'unmatched legacy rates')
    print('Matched 224/224 remaining values to the transcription of the submitted tables (no trial-level archive).')

# For the non-simulation table, round only when projecting the full-precision
# summary onto the printed four-decimal entries.
emp=load(ROOT/'empirical'/'output'/'summary.csv')
emp={r['mode']:r for r in emp}
data=[row for row in cells(main[4]) if row[0] in ['Raw returns','Leverage-adjusted residuals']]
check(len(data)==2,data)
for row,mode in zip(data,['raw','adjusted']):
    check(row[1:]==[format(D(emp[mode][field]),'.4f') for field in ['tau','MOD','mod_p','CA','ca_p']],row)
print('Table 5: 10/10 values matched empirical/output/summary.csv to four decimals.')

# Figure inputs: the KIMG and KIME ordinates come from the submitted graphic.
for filename,column in [('MOD_Kim_Gamma.csv','MOD_Gamma'),('CA_Kim_v9.csv','CA_MOD_finite')]:
    grid=index(load(SIM/filename),('case','index'))
    check(len(grid)==15,filename)
    for (c,i),r in grid.items():
        case,parameter=(0,0) if i==0 else (c,D(r['parameter']))
        expected=all_direct[6,300,50,case,parameter,D('.5')][column]
        check(D(r['power'])==D(expected) and D(r['power'])*1000==int(r['rejections']),(filename,c,i))
print('Figure 1 (supplement): 30/30 MOD and CA-MOD input ordinates matched the joint summary.')
