from clinical import *
from impute import as_coded
def cat(series):
    x=pd.get_dummies(series,dtype=float).T
    x.loc[:,series.isna()]=np.nan
    return x
def run_gs(n):
    a=np.load('build/'+n+'_blocks.npz'); ids=a['ids']; t,d=a['t']
    c=readtc(n,'Clin','merged.picked.txt',skiprows=[1],low_memory=False)
    c.columns=c.columns.str.upper()
    c=c.loc[:,ids]
    if n=='GBM':
        e=pd.read_excel('sources/gold_gbm.xlsx',header=2,index_col=0).loc[ids]
        data=[(c.loc[['years_to_birth']].values.astype(float),False),(cat(e['Expression\nSubclass']).values,True),
        (np.vstack([cat(e['MGMT Status']).loc['METHYLATED'],cat(e['IDH1\n status']).loc['WT']]),False)]
    if n=='LUAD':
        e=pd.read_excel('sources/gold_luad.xlsx',sheet_name=6,header=4,index_col=0).loc[ids]
        data=[(cat(e.expression_subtype).values,True),(cat(c.loc['pathology_N_stage']).values,True)]
    rec=[]
    folds,test=readsplit(n)
    for mode in ['legacy','paired','train']:
        blocks=[]
        for x,is_mult in data:
            m=np.isnan(x)
            z=as_coded(x) if mode=='legacy' else (impute_rows(x,slice(None)) if mode=='paired' else x)
            blocks.append((z,is_mult))
        print(n,mode,[int(np.isnan(x).sum()) for x,_ in data])
        ref=pd.read_csv(out/'digitized.csv').query('cohort==@n and model==11').iloc[0]
        for j,fold in enumerate(folds+[test]):
            tr=~np.isin(ids,test+fold);va=np.isin(ids,fold)
            bits=[]
            for x,is_mult in blocks:
                if mode=='train':x=impute_rows(x,tr)
                x=x[x[:,tr].sum(axis=1)!=0]
                bits.append(x[:-1] if is_mult else x)
            Z=np.vstack([np.ones((1,len(t)))]+bits).T
            b=np.r_[np.log(d[tr].sum()/t[tr].sum()),np.zeros(Z.shape[1]-1)]
            for _ in range(5):
                eta=Z[tr].dot(b)
                r=t[tr]*np.exp(eta)
                b=np.linalg.lstsq(Z[tr]*np.sqrt(r)[:,None],np.sqrt(r)*(eta+d[tr]/r-1),rcond=None)[0]
            C=cstat(t[va],d[va],-Z[va].dot(b))
            rec.append([n,mode,j,C,ref['abcde'[j]] if j<5 else np.nan])
    return pd.DataFrame(rec,columns=['cohort','mode','split','C','plot'])
if __name__=='__main__':
    df=pd.concat([run_gs(n) for n in ['GBM','LUAD']])
    print(df.round(6));df.to_csv(out/'gold.csv',index=False)
