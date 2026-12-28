"""Cross-check the numbers in the report and isolate two historical implementation details."""
from compare import *
import scipy, scipy.stats
from types import SimpleNamespace
from impute import as_coded
import json,textwrap
from factor import infer, update
from sklearn import linear_model
def validations():
    v={}
    # Pinned pandas 0.19.2 code path from its official source distribution.
    src=Path('sources/indexing019.py').read_text()
    assert 'indexer = maybe_convert_ix(*indexer)' in src
    ns={'np':np,'ABCSeries':pd.Series,'Index':pd.Index}
    exec(src[src.index('def maybe_convert_ix('):src.index('def is_nested_tuple(')],ns)
    demo=np.array([[np.nan,2,4],[6,np.nan,12],[11.,12,13]])
    before=demo.copy();ii=np.where(np.isnan(demo))
    demo[ns['maybe_convert_ix'](*ii)]=np.take(np.nanmean(demo,1),ii[0])
    assert np.array_equal(demo,as_coded(before))
    v['demo']=demo.tolist()
    src=(code/'survival_funct_v1.py').read_text()
    # Verify the two conditional simulation calls without relying on historical fit files.
    block=src[src.index('            if not weibull:',src.index('        weibull_c =0.5',src.index('def gen_data_to_csv('))+1):]
    block=block[block.index('            if not weibull:',24):]
    block=textwrap.dedent(block[:block.index('            tE = np.min')])
    for flag in (False,True):
        calls=[]
        def wb(shape,**kwargs): calls.append(['Weibull',shape]);return np.ones((1,5))
        def ex(*args): calls.append(['Exponential',1]);return np.ones((1,5))
        ns=dict(np=SimpleNamespace(exp=np.exp,random=SimpleNamespace(exponential=ex)),scipy=SimpleNamespace(stats=SimpleNamespace(weibull_min=SimpleNamespace(rvs=wb))),wt=np.ones((1,2)),Lam=1.,Z=np.ones((2,5)),thetac=(np.ones((1,2)),1.),sim_type=1,weibull=flag,weibull_c=.5,datatypec='cindIC')
        exec(block,ns)
        v['simulation_calls_'+str(flag)]=calls
        assert len(calls)==2 and calls[0]==calls[1]
    # Verify vectorized normal/binomial E and M updates on a toy example against unaltered functions.
    ns=dict(np=np,scipy=scipy,linear_model=linear_model)
    for f in ['lamxi','E_step_no_surv','M_step_Norm','M_step_BIN']:
        snippet=src[src.index('def '+f+'('):].split('\ndef ',1)[0]
        exec(snippet,ns)
    rng=np.random.default_rng(2);n=15;k=2
    x=rng.normal(size=(9,n));a=rng.binomial(1,.35,size=(6,n));W=rng.normal(size=(9,k));psi=np.ones(9)
    B=rng.normal(size=(6,k));mu=a.mean(axis=1);xi=np.ones_like(a)
    pars=[[x,('normal',(W,np.zeros(9),psi[:,None]),[False])],[a,('binom',(B,mu,xi,1),[False])]]
    m,C=infer(x,a,W,psi,B,mu,xi)
    with contextlib.redirect_stdout(io.StringIO()):
        z,S=ns['E_step_no_surv'](pars,k)
        wn,pn=ns['M_step_Norm'](W,psi[:,None],x,z,S,[False])
        bn,mn,xi1,_=ns['M_step_BIN'](B,mu,xi,np.zeros((1,n)),1,a,z,S,[False],'binom')
    ans=update(x,a,m,S,B,mu)
    v['max_abs_E_M_error']=max(float(abs(u-r).max()) for u,r in zip([m,C+m[:,:,None]*m[:,None,:],*ans],[z.T,S,wn,pn.ravel(),bn,mn,xi1]))
    assert v['max_abs_E_M_error']<1e-10
    for k,files in [('PCA',list(out.glob('*_multi.csv'))),('L1',[out/'L1.csv']),('GS',[out/'gold.csv'])]:
        d=pd.concat([pd.read_csv(f) for f in files])
        if k=='GS':d=d[d['mode']=='legacy'].copy();d['model']=11
        cv=d[d.split<5]
        test=d[d.split==5].merge(pd.read_csv(out/'table2.csv'),on=['cohort','model'])
        err=max(abs(cv.C-cv['plot']))
        assert err<3e-6 and max(abs(test.C-test.test))<.005
        v[k]=[len(cv),float(err),len(test)]
    v['imputation']=pd.concat([pd.read_csv(f) for f in out.glob('*_impute.csv')])[['missing','observed_changed','changed_heldout','wrong_fill']].sum().to_dict()
    v['calibration']='fold agreement tolerance 3e-6, held-out compared at printed precision'
    for name in ['LGG','GBM','LUSC','LUAD']:
        frame=pd.read_csv(out/(name+'_multi.csv'))
        base=pd.read_csv(out/(name+'_rna.csv'))
        assert np.array_equal(base.C,frame.C)
        if name!='LUAD':assert np.array_equal(frame.C,pd.read_csv(out/(name+'_as_coded.csv')).C)
    print(v)
    (out/'validation.json').write_text(json.dumps(v,indent=2))
if __name__=='__main__':validations()
