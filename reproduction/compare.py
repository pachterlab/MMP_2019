"""Reconstruct the search from the PDF's plotted point centers and published SI-7 rule."""
from pathlib import Path
import os, contextlib, io, re, subprocess
import numpy as np, pandas as pd, pdfplumber as pp
os.chdir(Path(__file__).resolve().parents[1])
import sys
sys.path.insert(0, str(Path('software/survival').resolve()))
from corrections import impute_rows, best_position
code=Path('sources/revision/survival')
config=code.parent/'config_files'
out=Path('checks')
def read_table():
    raw=subprocess.check_output(['pdftotext','-layout','-f','12','-l','12','sources/article.pdf','-']).decode()
    rows=[]
    for line in raw.splitlines():
        m=re.match(r'^\s*(?:(LGG|GBM|LUAD|LUSC|SIM\d)\s+)?(\d+)∗?\s+(.*?)\s+(0\.\d\d)\s+(0\.\d\d)\s+(0\.\d\d)\s*$',line)
        if not m: continue
        if m[1]: cohort=m[1]
        i=int(m[2])
        rows.append([cohort,i,'FA' if i<4 else 'L1' if i<7 else 'PCA' if i<11 else 'GS',' '.join(m[3].split()),*map(float,m.groups()[-3:])])
    assert len(rows)==31,len(rows)
    df=pd.DataFrame(rows,columns=['cohort','model','family','description','test','mean','sd'])
    df.to_csv(out/'table2.csv',index=False)
    return df
def published_selector(frame):
    src=(code/'survival_funct_v1.py').read_text()
    s=src[src.index('def get_best('):src.index('def new_project(')]
    scope={'np':np}
    exec(s,scope)
    with contextlib.redirect_stdout(io.StringIO()): k=scope['get_best'](frame)
    return None if k is None else frame.index[k]
def select(frame):
    """SI-7, exclude candidates with failed fits, as explicitly stated for GBM."""
    frame=frame.dropna()
    if not len(frame):return None
    means=frame.mean(axis=1);sd=frame.std(axis=1,ddof=0)
    lo,hi=means-sd,means+sd
    while True:
        best=means.idxmax()
        means=means.loc[means.index.intersection(lo.index[(lo>lo[best])&(hi<hi[best])])]
        if len(means)==0:return best
def extract():
    raw=[]
    for name,pageno,left,y0,step in [('LGG',8,122.5,.50,.05),('GBM',20,174.9,.2,.1),('LUAD',23,174.9,.3,.1),('LUSC',25,174.9,.1,.1),('SIM4',18,175.2,.2,.1)]:
        with pp.open('sources/'+('article' if pageno==8 else 'supp')+'.pdf') as pdf:
            p=pdf.pages[pageno-1];main=pageno==8
            w=5.4 if main else 3.9 if pageno==18 else 3.8
            ticks=sorted(set(round(l['top'],4) for l in p.lines if abs(l['x0']-left)<.1 and abs(l['width']-.4*w)<.08 and l['height']<.01 and (l['top']>400 if pageno==20 else l['top']<360 if not main else l['top']>350)),reverse=True)
            print(name,ticks)
            scale=np.polyfit(ticks,y0+step*np.arange(len(ticks)),1)
            dots=[c for c in p.curves if abs(c['height']-w)<.06 and abs(c['width']-w)<.06 and c['x0']<370 and (not main or str(c['non_stroking_color']).endswith('49804)'))]
            if main:dots=dots[::2] # overprinted fill/stroke
            for k in range(11 if name=='SIM4' else 12):
                x=(139.2+19.38*k if main else 189.9+16.62*k if name=='SIM4' else 186.9+13.96*k)
                points=[np.polyval(scale,(c['top']+c['bottom'])/2) for c in dots if abs(c['x0']-x)<.45]
                bars=[np.polyval(scale,l['top']) for l in p.lines if abs(l['x0']-x)<.45 and abs(l['width']-w)<.06]
                assert len(points)==5 or (name=='GBM' and k in (1,2,3)),(name,k,points)
                if points:
                    assert abs(np.mean(points)-bars[0])<.0001,(name,k,points,bars)
                raw.append([name,k,len(points),*points,*[np.nan]*(5-len(points)),bars[0] if bars else np.nan,np.std(points) if points else np.nan])
    df=pd.DataFrame(raw,columns=['cohort','model','n']+list('abcde')+['bar','sd'])
    df.to_csv(out/'digitized.csv',index=False)
    return df
def main():
    tbl=read_table();df=extract()
    joined=tbl.merge(df,on=['cohort','model'])
    joined.to_csv(out/'cv_match.csv',index=False)
    print(joined.loc[(abs(joined['bar']-joined['mean'])>.00505)|(abs(joined['sd']-joined['sd_y'])>.00505)] if 'sd' in joined else joined.loc[(abs(joined.bar-joined['mean'])>.00505)|(abs(joined.sd_x-joined.sd_y)>.00505)])
    records=[]
    for name,d in df.groupby('cohort',sort=False):
        f=d.set_index('model')[list('abcde')]
        print(name,d[d.model.between(7,10)][['bar','sd']].values.round(5).T)
        for fam,fr,to in [('FA',0,4),('L1',4,7),('PCA',7,11)]:
            ref=int(tbl[(tbl.cohort==name)&(tbl.family==fam)].model.iloc[0])
            sub=f.iloc[fr:to]
            curr=published_selector(f.iloc[fr:min(10,to)])
            mod=published_selector(sub)
            rule=select(sub)
            print(fam,ref,curr,mod,rule)
            records.append([name,fam,ref,curr,mod,rule])
    pd.DataFrame(records,columns=['cohort','family','paper','released','slice_fixed','SI7']).to_csv(out/'selections.csv',index=False)
if __name__=='__main__': main()
