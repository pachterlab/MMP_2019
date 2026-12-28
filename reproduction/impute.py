"""Run the released imputer and count the cells edited in the recovered beta-value matrices."""
from clinical import *
def as_coded(x):
    s=(code/'survival_funct_v1.py').read_text().split('def nan_to_mean(')[1].split('def cross_val_sfa(')[0]
    ns={'np':np,'pd':pd}
    exec('def nan_to_mean('+s,ns)
    with contextlib.redirect_stdout(io.StringIO()):
        return ns['nan_to_mean']([pd.DataFrame(x.copy())])[0].values
def check(n,a,ids):
    folds,te=readsplit(n);test=np.isin(ids,te)
    miss=np.isnan(a);r,c=np.where(miss)
    expect=a.copy();means=np.nanmean(a,axis=1)
    expect[miss]=means[r]
    print('impute',n,a.shape,len(r),len(set(r)),len(set(c)),flush=True)
    b=as_coded(a)
    assert np.isfinite(b).all()
    old=a.copy()
    old[np.ix_(r,c)]=means[r]
    assert np.allclose(old,b)
    changed=~np.isclose(a,b,rtol=0,atol=1e-12)&~miss
    wrong=~np.isclose(expect,b,rtol=0,atol=1e-12)&miss
    block=np.zeros_like(miss);block[np.ix_(np.unique(r),np.unique(c))]=True
    rec=[n,*a.shape,len(r),len(set(r)),len(set(c)),block.sum(),changed.sum(),changed[:,test].sum(),wrong.sum(),abs((expect-b)[changed]).mean(),np.sum(changed.any(axis=0))]
    pd.DataFrame([rec],columns=['cohort','probes','patients','missing','rows','columns','rect','observed_changed','changed_heldout','wrong_fill','mean_abs_change','affected_patients']).to_csv(out/(n+'_impute.csv'),index=False)
    print(rec,flush=True)
    return b
if __name__=='__main__':
    z=np.array([[np.nan,2,4],[6,np.nan,12],[11.,12,13]])
    print('demo',as_coded(z))
