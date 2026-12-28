from compare import *
os.environ.setdefault('MPLCONFIGDIR',str(Path('build/mpl').absolute()))
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
ink='#15334A';orange='#B54123';teal='#007774';blue='#116BA3';grey='#526A7D'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'xtick.color':grey,'ytick.color':grey,'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b7c8d2','pdf.fonttype':42})
def save(f,n):
    f.savefig('figures/'+n+'.pdf',bbox_inches='tight',pad_inches=.04);f.savefig('figures/'+n+'.png',dpi=200,bbox_inches='tight',pad_inches=.04);plt.close(f)
from impute import as_coded
# A fully synthetic matrix illustrates which observed cells change.
a=np.array([[np.nan,2.,4.],[6.,np.nan,12.],[11.,12.,13.]])
f,axes=plt.subplots(1,3,figsize=(9.25,1.95),gridspec_kw={'wspace':.20})
for j,(ax,x,lab) in enumerate(zip(axes,[a,as_coded(a),impute_rows(a,slice(None))],
                    ['A    Input','B    Original code','C    Corrected code'])):
    ax.axis('off')
    ax.set(xlim=(-.40,3),ylim=(3,0))
    ax.set_title(lab,loc='left',fontsize=12,fontweight='bold',pad=21)
    for col in range(3):
        ax.text(col+.5,-.23,'Sample '+str(col+1),ha='center',fontsize=9,color=grey)
    for i in range(3):
        ax.text(-.08,i+.5,'F'+str(i+1),va='center',ha='right',fontsize=9,color=grey)
        for col in range(3):
            blank=np.isnan(a[i,col])
            changed=not blank and x[i,col]!=a[i,col]
            clr=teal if blank else orange if changed else ink
            ax.add_patch(Rectangle((col,i),.98,.95,fc='#d2f1eb' if blank else '#fbe1d9' if changed else '#edf2f6',ec='white'))
            ax.text(col+.49,i+.49,'—' if np.isnan(x[i,col]) else '%d'%x[i,col],
                    ha='center',va='center',fontsize=12,color=clr,fontweight='bold' if blank or changed else 'normal')
save(f,'cells')
z=np.load('build/projections.npz')
fig,aa=plt.subplots(1,3,figsize=(9.4,2.75),sharex=True,sharey=True)
for ax,key,name in zip(aa,['pub','legacy','train'],['A   Published Fig. 2A','B   Original code refit','C   Corrected refit']):
    x,y=z[key].T
    ax.scatter(x[42:],y[42:],s=14,marker='v',fc=teal,ec='white',lw=.32,alpha=.82)
    ax.scatter(x[:42],y[:42],s=14,fc=orange,ec='white',lw=.32,alpha=.92)
    ax.set_title(name,fontsize=10,fontweight='bold',loc='left')
    ax.set_xlim(-.19,.19);ax.set_ylim(-.21,.15);ax.set_xticks([-.1,0,.1]);ax.tick_params(labelsize=8)
    ax.set_xlabel('Factor 1',fontsize=9)
aa[0].set_ylabel('Factor 2',fontsize=9)
save(fig,'geometry')
fig,aa=plt.subplots(2,2,figsize=(9.15,4.55),gridspec_kw={'wspace':.31,'hspace':.62})
for ax,n,headline,limits in zip(aa.flat,['LGG','GBM','LUAD','LUSC'],['LGG    4 → 5','GBM    3 → 5','LUAD    3 → 3','LUSC    2 → 15'],[(.615,.905),(.32,.76),(.435,.77),(.1,.85)]):
    g=pd.read_csv(out/(n+'_multi.csv')).query('split < 5')
    picked=int(pd.read_csv(out/'selections.csv').query('cohort==@n and family=="PCA"').slice_fixed.iloc[0])
    for i,(k,d) in enumerate(g.groupby('dimension')):
        y=3-i;v=d.C.values
        ax.hlines(y,v.mean()-v.std(),v.mean()+v.std(),color='#bbcad1',lw=3,zorder=1)
        ax.scatter(v,y+np.linspace(-.13,.13,5),s=24,edgecolors='white',lw=.5,fc=orange if i==3 else blue,zorder=2)
        ax.plot([v.mean(),v.mean()],[y-.24,y+.24],c=ink,lw=1.8,zorder=3)
        if i+7==picked:ax.text(limits[1],y,'✓',ha='right',va='center',color=teal,fontsize=14,fontweight='bold')
    ax.set_yticks(range(4),labels=list(reversed(sorted(g.dimension.unique()))))
    ax.set_ylim(-.5,3.53);ax.set_xlim(*limits)
    ax.grid(axis='x',color='#e1e9ed',lw=.45);ax.set_axisbelow(True)
    ax.tick_params(labelsize=9);ax.get_yticklabels()[0].set_color(orange);ax.get_yticklabels()[0].set_weight('bold')
    ax.set_title(headline,fontsize=11,fontweight='bold',loc='left')
    ax.set_ylabel('PCs',fontsize=9)
    ax.set_xlabel('Validation C-index',fontsize=9,labelpad=1)
save(fig,'selection')
g=pd.read_csv(out/'grid.csv')
fig,aa=plt.subplots(1,2,figsize=(9.15,2.58),gridspec_kw={'wspace':.22})
for ax,n in zip(aa,['LGG','LUSC']):
    d=g[(g.cohort==n)&(g.split<5)]
    for i,(k,s) in enumerate(d.groupby('k')):
        a=s[s['mode']=='legacy'];b=s[s['mode']=='train']
        for j,(_,v) in enumerate(a.iterrows()):
            q=i+(j-2)*.165;p=b[b.split==v.split].iloc[0]
            ax.plot([q,q],[v.C,p.C],color='#9eacb9',lw=1.3,zorder=1)
            ax.scatter(q,p.C,s=22,color=teal,marker='D',zorder=3)
            ax.scatter(q,v.C,s=36,fc='none',edgecolor=orange,lw=1.05,zorder=4)
            ax.scatter(q,v['plot'],s=9,marker='_',c=ink,zorder=5)
    ax.set_xticks(range(4),labels=sorted(d.k.unique()));ax.set_xlabel('Factors')
    ax.set_title(n,fontsize=11,loc='left',weight='bold')
    ax.grid(axis='y',color='#e5ebef',lw=.6);ax.set_axisbelow(True)
    ax.tick_params(labelsize=9)
aa[0].set_ylabel('Validation C-index')
save(fig,'impact')
