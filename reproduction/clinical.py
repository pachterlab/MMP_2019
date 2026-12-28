from sim import *
import tarfile,sys,scipy.stats as st
def readtc(cohort,kind,suffix,**kwargs):
    filename=next(Path('build').glob(cohort+'_'+kind+'*.tgz'))
    with tarfile.open(filename) as tar:
        member=next(m for m in tar if m.name.endswith(suffix))
        return pd.read_csv(tar.extractfile(member),sep='\t',index_col=0,**kwargs)
def filter_x(x,cut=.3):
    x=x[np.isnan(x).mean(axis=1)<.1]
    return x[st.rankdata(np.nanvar(x,axis=1))>(1-cut)*len(x)]
def get(cohort):
    folds,test=readsplit(cohort)
    ids=sorted(sum(folds,[])+test)
    cli=readtc(cohort,'Clin','merged.picked.txt',skiprows=[1],low_memory=False)
    cli.columns=cli.columns.str.upper()
    c=cli.loc[:,ids].astype(str)
    d=c.loc['vital_status'].astype(float).values
    t=np.where(d,c.loc['days_to_death'].astype(float),c.loc['days_to_last_followup'].astype(float))
    assert set(np.unique(d))<={0.,1.} and np.isfinite(t).all()
    print(cohort,len(t),int(d.sum()),'0 time',sum(t==0),'test events',int(sum(d[np.isin(ids,test)])))
    t[t==0]=np.min(t[t>0])/10
    X=[]
    for ismir in ([False,True] if cohort in ['LGG','LUAD'] else [False]):
        df=readtc(cohort,'Merge_mir' if ismir else 'Merge_rna','data.txt',skiprows=[1])
        if ismir: df=df.iloc[:,1::3]
        df.index=df.index.str.split('|',regex=False).str[0]
        df=df[(df.index!='?')&(~df.index.duplicated())]
        df=df.loc[:,df.columns.str[13:15]=='01']
        df.columns=df.columns.str[:12]
        df=df.loc[:,~df.columns.duplicated()]
        x=filter_x(df.loc[:,ids].values.astype(float))
        print(x.shape,int(np.isnan(x).sum()))
        assert np.isfinite(x).all()
        X.append(x)
    return np.vstack(X),pd.DataFrame([t,d],columns=ids)
def run(cohort,X,sv,it=10):
    folds,test=readsplit(cohort)
    dims=[2,5,10,15] if cohort=='LUSC' else [2,3,4,5]
    art=pd.read_csv(out/'digitized.csv').query('cohort==@cohort and 7<=model<=10').set_index('model')
    t,d=sv.values;rec=[]
    for j,fold in enumerate(folds+[test]):
        tr=np.where(~sv.columns.isin(fold+test))[0]
        v=sv.columns.get_indexer(fold)
        if min(v)<0:raise ValueError
        x=impute_rows(X,tr) if np.isnan(X).any() else X
        for k,c,unc,kept in fit(x,t,d,tr,v,max(dims),it):
            if k not in dims:continue
            row=7+dims.index(k)
            ref=art.loc[row,'abcde'[j]] if j!=5 else np.nan
            rec.append([cohort,j,row,k,c,ref,unc,kept,int(d[v].sum())])
    df=pd.DataFrame(rec,columns=['cohort','split','model','dimension','C','plot','uncensored_C','features','events'])
    print(df.pivot(index='dimension',columns='split',values='C').round(6))
    print('max error',abs(df.C-df['plot']).max(),'matched',sum(abs(df.C-df['plot'])<.00001))
    return df
if __name__=='__main__':
    for n in sys.argv[1:] or ['LUSC','GBM','LGG','LUAD']:
        x,s=get(n)
        run(n,x,s).to_csv(out/(n+'_rna.csv'),index=False)
