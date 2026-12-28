"""Sensitivity only. Integrate two Gaussian projections for a deterministic joint E-step."""
from clinical import *
import scipy.linalg, scipy.special
from scipy.special import expit
def ppca(x,k):
    u,s,v=scipy.linalg.svd(x,full_matrices=False)
    p,n=x.shape
    psi=(s[k:]**2).sum()/n/(p-k)
    return u[:,:k]*np.sqrt(s[:k]**2-psi), np.full(p,psi)
def lam(x):
    return np.where(x<1e-8,.125,(expit(x)-.5)/(2*np.maximum(x,1e-14)))
def outer(x):
    return x[:,:,None]*x[:,None,:]
def infer(x,a,W,psi,B,mu,xi):
    k=W.shape[1];J=W.T/psi
    l=2*lam(xi)
    Lin=J.dot(x)+B.T.dot(a-.5-l*mu[:,None])
    P=(np.eye(k)+J.dot(W))[None]+l.T.dot(outer(B).reshape(len(B),-1)).reshape(-1,k,k)
    C=np.linalg.inv(P)
    return np.einsum('nij,jn->ni',C,Lin),C
def update(x,a,m,second,B,mu):
    Q=second.sum(axis=0)
    T=x.dot(m);W=T.dot(np.linalg.inv(Q))
    psi=((x*x).sum(axis=1)-(T*W).sum(axis=1))/m.shape[0]
    k=m.shape[1]
    xi2=outer(B).reshape(len(B),-1).dot(second.reshape(len(m),-1).T)+2*mu[:,None]*B.dot(m.T)+mu[:,None]**2
    xi=np.sqrt(np.maximum(xi2,0))
    l=2*lam(xi)
    M=l.dot(second.reshape(len(m),-1)).reshape(-1,k,k)
    rhs=(a-.5-mu[:,None]*l).dot(m)
    Bp=np.linalg.solve(M,rhs[:,:,None])[:,:,0]
    mup=(a-.5-l*Bp.dot(m.T)).sum(axis=1)/l.sum(axis=1)
    return W,psi,Bp,mup,xi
def quadrature(m,C,w,t,d,order):
    # z=m+L*u+residual. Columns of L span both log-risk directions in whitened space.
    n,k=m.shape
    A=np.linalg.cholesky(C)
    Q,_=np.linalg.qr(np.einsum('nji,jk->nik',A,w[1:,:]))
    L=np.einsum('nij,njk->nik',A,Q)
    R=C-np.einsum('nij,nkj->nik',L,L)
    node,weight=np.polynomial.hermite_e.hermegauss(order)
    grid=np.stack(np.meshgrid(node,node),axis=-1).reshape(-1,2)
    logq=np.log(np.outer(weight,weight).ravel())
    z=m[:,None,:]+np.einsum('nkd,bd->nbk',L,grid)
    eta=w[0]+np.einsum('nbk,kd->nbd',z,w[1:])
    obs=np.c_[d,1-d]
    r=t[:,None,None]*np.exp(eta)
    prob=scipy.special.softmax(logq[None,:]+(eta*obs[:,None,:]-r).sum(axis=2),axis=1)
    def moments(q):
        mm=np.einsum('nb,nbk->nk',q,z)
        ss=np.einsum('nbk,nbi->nki',z*q[:,:,None],z)+R*q.sum(axis=1)[:,None,None]
        return mm,ss
    Ez,E2=moments(prob)
    new=w.copy()
    for h in range(2):
        mass=prob*r[:,:,h]
        v,M=moments(mass)
        g=np.r_[obs[:,h].sum()-mass.sum(),obs[:,h].dot(Ez)-v.sum(axis=0)]
        H=np.zeros((k+1,k+1))
        H[0,0]=mass.sum()
        H[1:,0]=H[0,1:]=v.sum(axis=0)
        H[1:,1:]=M.sum(axis=0)
        new[:,h]+=np.linalg.solve(H,g)
    return Ez,E2,new
def train(data,tr,va,k,mode='legacy',order=8,sign=False,return_maps=False):
    t,d=data['t'][:,tr]
    y,dy=data['t'][:,va]
    xx=[];xxv=[];ww=[];ps=[]
    for block in ['rna','micro','cn','cnv','meth']:
        x=data[block].copy()
        if not len(x):continue
        if block=='meth':
            if mode=='legacy':x=data['legacy']
            elif mode in ('train', 'paired'):
                x=impute_rows(x,tr if mode=='train' else slice(None))
            else:
                raise ValueError(mode)
        x=x[x[:,tr].sum(axis=1)!=0]
        center=x[:,tr].mean(axis=1,keepdims=True)
        U=x[:,tr]-center
        W,p=ppca(U,k)
        if sign and block=='meth':W=-W
        ww.append(W);ps.append(p);xx.append(U);xxv.append(x[:,va]-center)
    x=np.vstack(xx);v=np.vstack(xxv);W=np.vstack(ww);psi=np.hstack(ps)
    a=data['binary']
    a=a[a[:,tr].sum(axis=1)!=0]
    av=a[:,va];a=a[:,tr]
    mu=a.mean(axis=1)
    B=ppca(a-mu[:,None],k)[0];xi=np.ones_like(a)
    w=np.zeros((k+1,2));w[0]=np.log([d.sum(),len(d)-d.sum()])-np.log(t.sum())
    minp=[]
    for i in range(10):
        m,C=infer(x,a,W,psi,B,mu,xi)
        if order:
            m,S,w=quadrature(m,C,w,t,d,order)
        else:S=C+outer(m)
        W,psi,B,mu,xi=update(x,a,m,S,B,mu)
        minp.append(psi.min())
        assert psi.min()>0 and np.isfinite(W).all()
    if not order:
        m,C=infer(x,a,W,psi,B,mu,xi)
        Z=np.c_[np.ones(len(t)),m]
        for i in range(10):
            r=t*np.exp(Z.dot(w[:,0]))
            w[:,0]+=np.linalg.solve(Z.T.dot(r[:,None]*Z),Z.T.dot(d-r))
    z,V=infer(v,av,W,psi,B,mu,xi.mean(axis=1,keepdims=True))
    if return_maps:return infer(x,a,W,psi,B,mu,xi)[0],z
    beta=w[1:,0]
    pred=-z.dot(beta)-w[0,0]+(.5*np.einsum('j,njk,k->n',beta,V,beta) if order else 0)
    assert np.isfinite(pred).all()
    return cstat(y,dy,pred),min(minp),pred
def runall(cohorts,orders,foldsflag=False):
    rows=[]
    for n in cohorts:
        cache=np.load('build/'+n+'_blocks.npz')
        data={i:cache[i] for i in cache}
        ids=data['ids']
        folds,test=readsplit(n)
        k={'LGG':5,'GBM':2,'LUAD':3,'LUSC':15}[n]
        for j,fold in enumerate(folds+[test]):
            if not foldsflag and j!=5:continue
            tr=~np.isin(ids,test+fold);va=np.isin(ids,fold)
            for order in orders:
                for mode in (['legacy','paired','train','flip'] if len(data['meth']) else ['legacy']):
                    c,psi,p=train(data,tr,va,k,'legacy' if mode=='flip' else mode,order,mode=='flip')
                    if mode=='legacy':ref=p
                    rho=st.spearmanr(ref,p).statistic
                    rows.append([n,k,j,mode,order,c,psi,rho])
                    print(n,k,j,mode,order,round(c,5),round(psi,6),round(rho,4),flush=True)
                    pd.DataFrame(rows,columns=['cohort','k','split','mode','order','C','min_psi','rho']).to_csv(out/('factor_cv.csv' if foldsflag else 'factor.csv'),index=False)
if __name__=='__main__':
    runall(['GBM','LGG','LUSC','LUAD'],[8,14,0])
