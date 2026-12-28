"""Replicate PCA arm from deposited SIM5, test generator, and check all splits."""
from compare import *
import json
def readsplit(n):
    root=config/n
    def file(p): return pd.read_csv(p,index_col=0).iloc[:,0].tolist()
    return [file(root/'cv_5_samples_splits'/('cv_sample_split_%d.csv'%i)) for i in range(5)],file(root/'test_samples.csv')
def checksplit():
    rec=[]
    for n,total in zip(['LGG','GBM','LUAD','LUSC','SIM1','SIM2','SIM3','SIM4','SIM5'],[279,71,172,104,279,279,71,279,279]):
        folds,test=readsplit(n)
        flat=sum(folds,[])+test
        rec.append([n,total,len(set(flat)),len(flat)-len(set(flat)),len(set(sum(folds,[]))&set(test)),*map(len,folds),len(test)])
        if n.startswith('SIM'): assert set(flat)=={'sim_%d'%i for i in range(total)}
    df=pd.DataFrame(rec,columns=['cohort','paper','observed','repeats','overlap','v0','v1','v2','v3','v4','test'])
    print(df.to_string(index=False))
    df.to_csv(out/'split_check.csv',index=False)
def cstat(t,d,p):
    # earlier observed event, credit 1/2 for tied prediction, event before censor if t equal
    if not all(np.isfinite(arr).all() for arr in (t, d, p)):
        raise ValueError('Nonfinite value in concordance calculation')
    pair=(d[:,None]==1)&((t[:,None]<t)|((t[:,None]==t)&(d==0)))
    return float(((p[:,None]<p)+0.5*(p[:,None]==p))[pair].mean())
def fit(X,t,d,train,val,kmax=5,it=10):
    a=X[:,train]
    keep=a.sum(axis=1)!=0
    a=a[keep]
    mu=a.mean(axis=1,keepdims=True)
    a-=mu
    eig,V=np.linalg.eigh(a.T@a)
    V=V[:,::-1][:,:kmax]
    D=eig[::-1][:kmax]**.5
    U=a@(V/D)
    b=X[:,val][keep]-mu
    z=np.c_[np.ones(len(train)),V*D]
    zp=np.c_[np.ones(len(val)),b.T@U]
    ans=[]
    for k in range(2,kmax+1):
        x=z[:,:k+1]
        beta=np.r_[np.log(d[train].sum()/t[train].sum()),np.zeros(k)]
        for i in range(it):
            eta=x@beta
            r=t[train]*np.exp(eta)
            beta=np.linalg.lstsq(x*np.sqrt(r)[:,None],np.sqrt(r)*(eta+d[train]/r-1),rcond=None)[0]
        pred=np.exp(-zp[:,:k+1]@beta)
        ans.append([k,cstat(t[val],d[val],pred),cstat(t[val],np.ones(len(val)),pred),int(keep.sum())])
    return ans
def pca(X,sv,name='SIM5'):
    folds,test=readsplit(name)
    t,d=sv.values
    rec=[]
    for j,fold in enumerate(folds+[test]):
        tr=np.where(~sv.columns.isin(fold+test))[0]
        v=sv.columns.get_indexer(fold)
        assert min(v)>=0
        for k,c,unc,kept in fit(X,t,d,tr,v): rec.append([j,k,c,unc,kept])
    df=pd.DataFrame(rec,columns=['split','d','C','ignore_censoring','features'])
    df.to_csv(out/(name+'_pca.csv'),index=False)
    f=df.pivot(index='d',columns='split',values='C')
    cv=f.iloc[:,:5]
    print(name,'selected',published_selector(cv.iloc[:3]),published_selector(cv),select(cv))
    print(f.assign(avg=cv.mean(axis=1),sd=cv.std(axis=1,ddof=0)).round(6).to_string())
    print('all ones',df[df.split<5].groupby('d').ignore_censoring.mean().values)
def generator(Xs,sv,seed=93845983):
    r=np.random.RandomState(np.random.RandomState(seed).randint(2**32))
    z=r.standard_normal((279,5))
    xx=np.c_[np.ones(len(z)),z]
    tests=[]
    for j,x in enumerate(Xs):
        r.choice(len(x),0,replace=False)
        if j==1:
            r.binomial(1,np.full(x.shape,.4))
            continue
        N=r.normal(size=x.shape)
        res=[]
        for i in range(min(len(x),4)):
            u=np.c_[xx,N[i]]
            res.append(float(np.max(abs(u@np.linalg.lstsq(u,x[i],rcond=None)[0]-x[i]))))
        tests.append([j,max(res)])
    print('covariate checks',tests)
    t,d=sv.values
    fits=[]
    for flag in (1,0):
        lnexp=np.log(r.exponential(size=279))
        mask=d==flag
        for exponent in (1,2):
            y=np.log(t[mask])-lnexp[mask]*exponent
            b=np.linalg.lstsq(xx[mask],y,rcond=None)[0]
            e=xx[mask]@b-y
            fits.append([flag,exponent,len(e),np.sqrt(np.mean(e**2)),max(abs(e))])
        b=np.linalg.lstsq(np.c_[xx,lnexp][mask],np.log(t[mask]),rcond=None)[0]
        print(flag,'free fit',b)
    df=pd.DataFrame(fits,columns=['event','power','n','rms_log_residual','maxabs'])
    print(df)
    df.to_csv(out/'SIM5_generator.csv',index=False)
def load():
    root=config/'SIM5_data'
    sv=pd.read_csv(root/'survival.csv',index_col=0)
    print('survival',sv.shape,sv.iloc[1].sum(),sv.iloc[1,210:].sum(),sv.iloc[0].min())
    Xs=[];records=[]
    for i in range(6):
        df=pd.read_csv(root/('X_%d.csv'%i),index_col=0)
        assert df.columns.equals(sv.columns)
        x=df.values
        records.append([i,*df.shape,np.isnan(x).sum(),df.duplicated().sum(),df.T.duplicated().sum(),int(np.sum(np.std(x,axis=1)==0)),int(np.sum((x[:,:210]==0).all(axis=1)))])
        Xs.append(x)
    df=pd.DataFrame(records,columns=['block','rows','samples','missing','repeat_rows','repeat_cols','constant','zero_train'])
    df.to_csv(out/'SIM5_matrices.csv',index=False)
    print(df)
    return Xs,sv
if __name__=='__main__':
    checksplit()
    Xs,sv=load()
    generator(Xs,sv)
    pca(np.vstack(Xs),sv)
