from factor import *
n='LGG'
cache=np.load('build/'+n+'_blocks.npz')
data={i:cache[i] for i in cache}
ids=data['ids'];folds,test=readsplit(n)
tr=~np.isin(ids,test+folds[0]); va=np.isin(ids,folds[0])
with pp.open('sources/article.pdf') as pdf:
    p=pdf.pages[8]
    C=[c for c in p.curves if 240<c['top']<345 and 82<c['x0']<201 and 3.3<c['width']<3.4][::2]
    assert len(C)==168
    coordinates=np.array([[(c['x0']+c['x1'])/2,(c['top']+c['bottom'])/2] for c in C])
    pub=(coordinates-[83.479,249.781])*[.4/(199.988-83.479),-.4/(345.966-249.781)]+[-.20,.15]
    assert sum(len(c['pts'])==9 for c in C)==data['t'][1,tr].sum()
sort=np.argsort(-data['t'][1,tr],kind='stable')
dct={'pub':pub}
for mode in ['legacy','paired','train']:
    m,z=train(data,tr,va,2,mode,8,return_maps=True)
    m=m[sort]
    dct[mode]=m
    dct[mode+'_held']=z
    print(mode,'corr',np.corrcoef(pub.T,m.T)[:2,2:],'range',m.min(axis=0),m.max(axis=0))
    from scipy.spatial.distance import pdist
    print('geometry correlation',np.corrcoef(pdist(pub),pdist(m))[0,1])
np.savez('build/projections.npz',**dct)
