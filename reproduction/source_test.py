"""Use isolated published numeric routines, with the 2019 constants and new Python runtime."""
from clinical import *
import scipy.linalg, tempfile, time as tm
from sklearn import linear_model
os.environ.setdefault("MPLCONFIGDIR",str(Path('build/mpl').absolute()))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def original():
    ctx={'np':np,'pd':pd,'scipy':scipy,'os':os,'linear_model':linear_model,'time':tm.time,'plt':plt}
    text=(code/'cox_funct.py').read_text()
    for a,b in [('def cox(','def expected_cindex_cox('),('def PCAsoln(','def final_fit_pca_cox(')]:
        exec(text[text.index(a):text.index(b)],ctx)
    text=(code/'cindex_code.py').read_text()
    exec(text[text.index('def ksign('):text.index('def compare_two_cindex(')],ctx)
    return ctx
def L1(name,x,sv):
    folds,test=readsplit(name)
    art=pd.read_csv(out/'digitized.csv').query('cohort==@name and 4<=model<=6').set_index('model')
    t,d=sv.values;rec=[]
    for j,fold in enumerate(folds+[test]):
        tr=np.where(~sv.columns.isin(fold+test))[0];v=sv.columns.get_indexer(fold)
        for k,alpha in enumerate(([5000] if name=='GBM' else [1000])+[10000,100000]):
            with tempfile.TemporaryDirectory(dir='build') as tmp,contextlib.redirect_stdout(io.StringIO()):
                beta,L=ctx['cox'](x[:,tr],t[None,tr],d[None,tr],5,[True,alpha],tmp+'/')
            pred=-beta.dot(x[:,v])[0]
            C=cstat(t[v],d[v],pred)
            ref=art.loc[4+k,'abcde'[j]] if j!=5 else np.nan
            rec.append([name,j,k+4,alpha,C,ref,np.count_nonzero(beta)])
    f=pd.DataFrame(rec,columns=['cohort','split','model','penalty','C','plot','nnz'])
    print(name,'L1',sum(abs(f.C-f['plot'])<.00001),f[f.split==5].C.values)
    return f
def test(name,x,sv,dims):
    folds,test=readsplit(name)
    tr=np.where(~sv.columns.isin(test))[0];v=sv.columns.get_indexer(test)
    t,d=sv.values
    x=x[x[:,tr].sum(axis=1)!=0]
    rec=[]
    with tempfile.TemporaryDirectory(dir='build') as tmp,contextlib.redirect_stdout(io.StringIO()):
        U,P=ctx['PCAsoln'](x[:,tr],max(dims),tmp+'/')
        proj=U.T.dot(x[:,v]-x[:,tr].mean(axis=1,keepdims=True))
        for k in dims:
            for it in (5,10):
                beta,L=ctx['cox'](P[:k],t[None,tr],d[None,tr],it,[False],tmp+'/')
                pred=ctx['expsurvtime_cox'](proj[:k],beta,L,tmp+'/')
                C=cstat(t[v],d[v],pred.ravel())
                check=ctx['cindex_ties'](t[None,v],d[None,v],pred)[0].item() if it==10 and len(v)<31 else np.nan
                if np.isfinite(check): assert abs(C-check)<1e-10
                score=beta.dot(P[:k])[0]+np.log(L)
                w=t[tr]*np.exp(score)
                g=np.linalg.norm(np.linalg.qr(np.c_[np.ones(len(tr)),P[:k].T])[0].T@(d[tr]-w))
                pair=(d[v,None]==1)&((t[v,None]<t[v])|((t[v,None]==t[v])&(d[v]==0)))
                rec.append([name,k,it,C,check,g,pair.sum(),C*pair.sum(),np.min(abs((np.log(pred).T-np.log(pred))[pair]))])
    print(name,[(r[1],r[2],round(r[3],5),round(r[5],4)) for r in rec])
    return rec
ctx=original()
if __name__=='__main__':
    rec=[];all_l1=[]
    for n in sys.argv[1:] or ['LUSC','GBM','LGG','LUAD','SIM5']:
        if n=='SIM5':
            Xs,sv=load(); x=np.vstack(Xs)
        else:x,sv=get(n)
        rec+=test(n,x,sv,[2,5,10,15] if n=='LUSC' else [2,3,4,5])
        pd.DataFrame(rec,columns=['cohort','k','steps','C','source_C','score_norm','pairs','credit','min_loggap']).to_csv(out/'source_fit.csv',index=False)
        if n!='SIM5':
            all_l1.append(L1(n,x,sv))
            pd.concat(all_l1).to_csv(out/'L1.csv',index=False)
