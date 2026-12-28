"""Re-evaluate the clinical FA search with deterministic joint integration."""
from factor import *
from compare import select
def run(order=8):
    rows=[]
    fig=pd.read_csv(out/'digitized.csv')
    for n in (['GBM','LUSC','LGG','LUAD'] if order==8 else ['LUSC','LGG']):
        cache=np.load('build/'+n+'_blocks.npz')
        data={i:cache[i] for i in cache}
        ids=data['ids'];folds,test=readsplit(n)
        dims=[2,5,10,15] if n=='LUSC' else [2,3,4,5]
        for j,fold in enumerate(folds+[test]):
            tr=~np.isin(ids,test+fold);va=np.isin(ids,fold)
            for mode in ((['legacy','paired','train'] if order==8 else ['paired','train']) if len(data['meth']) else ['legacy']):
                for idx,k in enumerate(dims):
                    try:
                        c,psi,p=train(data,tr,va,k,mode,order)
                    except (AssertionError,np.linalg.LinAlgError):
                        c=psi=np.nan
                    if n=='GBM' and idx>0:ref=np.nan
                    else:ref=fig.query('cohort==@n and model==@idx')['abcde'[j]].iloc[0] if j<5 else np.nan
                    rows.append([n,j,k,mode,c,psi,ref,c if psi>0.00005 else np.nan])
                    print(n,j,k,mode,round(c,5),round(psi,7),flush=True)
                pd.DataFrame(rows,columns=['cohort','split','k','mode','C','min_psi','plot','accepted']).to_csv(out/('grid.csv' if order==8 else 'grid14.csv'),index=False)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 8)
