"""Recreate Figure S.1 and the numerical entries of Table S.1 from the daily outputs."""
import csv, json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np
base=Path(__file__).resolve().parent
out=base/'output'
def rows(name):
    with open(out/name,encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))
fill={r['交易日'] for r in rows('treatment.csv')}
assert len(fill)==4
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Serif','font.size':9.0,
                     'mathtext.fontset':'dejavuserif','axes.linewidth':.65,
                     'xtick.major.width':.65,'ytick.major.width':.65})
fig,axes=plt.subplots(1,2,figsize=(6.32,2.76),sharey=True)
fig.subplots_adjust(left=.114,right=.995,bottom=.132,top=.864,wspace=.083)
summaries=[]
dates=None
for ax,mode,title in zip(axes,('raw','adjusted'),('(a) Raw returns','(b) Leverage-adjusted residuals')):
    data=rows(mode+'_days.csv')
    s=json.loads((out/(mode+'.json')).read_text())
    assert len(data)==s['n']==243 and s['p']==50
    assert s['ca_m']==198
    assert abs(max(float(r['MOD_score'])**2 for r in data)-s['MOD'])<1e-10
    dates_here=[r['date'] for r in data]
    assert len(set(dates_here))==243 and fill.issubset(dates_here)
    if dates is not None: assert dates==dates_here
    dates=dates_here
    groups=[[r for r in data if int(r['weekday'])==g] for g in range(1,6)]
    y=[[float(r['abs_difference']) for r in a] for a in groups]
    assert [len(v) for v in y]==s['ns']==[48,49,50,49,47]
    assert np.allclose([np.median(v) for v in y],s['median'])
    print(mode,'Medians:',s['median'],'max:',max(map(max,y)))
    summaries.append(s)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='.87',lw=.48)
    ax.boxplot(y,patch_artist=True,widths=.62,showfliers=False,
        boxprops=dict(facecolor='.91',edgecolor='.12',lw=.85),
        medianprops=dict(color='black',lw=1.22,zorder=4),
        whiskerprops=dict(color='.20',lw=.78),capprops=dict(color='.20',lw=.78))
    rng=np.random.default_rng(31415)
    for i,v in enumerate(y):
        x=i+1+rng.uniform(-.209,.209,len(v))
        added=np.array([r['date'] in fill for r in groups[i]])
        ax.scatter(x[~added],np.asarray(v)[~added],s=4.9,c='.39',lw=0,zorder=3)
        ax.scatter(x[added],np.asarray(v)[added],s=22,c='white',edgecolor='black',marker='D',lw=.9,zorder=6)
    ax.spines[['top','right']].set_visible(False)
    ax.set(xticks=range(1,6),xticklabels=['Mon','Tue','Wed','Thu','Fri'],xlim=(.5,5.5))
    ax.set_title(title,fontsize=9.75,pad=7.5)
    ax.tick_params(axis='both',length=2.5,pad=4)
bound=np.ceil(20*max(float(r['abs_difference']) for mode in ('raw','adjusted') for r in rows(mode+'_days.csv')))/20
axes[0].set(ylim=(-.009,bound+.008),yticks=np.arange(0,bound+.001,.05))
axes[0].yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
axes[0].set_ylabel(r'$|\widehat{p}_i^B-\widehat{p}_i^W|$',fontsize=10.5,labelpad=5)
axes[1].spines['left'].set_visible(False)
axes[1].tick_params(left=False)
fig.savefig(base.parent/'SSE50_Weekdays_v35.pdf',metadata={'CreationDate':None,'Title':'Weekday comparisons for the SSE 50 constituents in 2020'})
with open(out/'summary.csv','w',encoding='utf-8',newline='') as f:
    cols=['mode','p','n','tau','MOD','mod_critical','mod_p','mod_se','CA','ca_critical','ca_p','ca_m','B','seed','maxdate']
    w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore')
    w.writeheader()
    w.writerows(summaries)
    for v in summaries:
        print(v['mode'],' & '.join(f'{v[k]:.4f}' for k in ['tau','MOD','mod_p','CA','ca_p']))
