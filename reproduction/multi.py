"""Independent multimodal reconstruction on the deposited splits. No patient outputs."""
from clinical import *
import csv
from impute import check
def mutations(n,ids):
    calls={}
    with tarfile.open(next(Path('build').glob(n+'_Mutation*.tgz'))) as tar:
        for m in tar:
            if not m.name.endswith('maf.txt'):continue
            lines=iter(x.decode('latin1').rstrip('\n\r').split('\t') for x in tar.extractfile(m) if not x.startswith(b'#'))
            header=next(lines)
            i,j,k,l=map(header.index,['Hugo_Symbol','Tumor_Sample_Barcode','Mutation_Status','Variant_Classification'])
            for row in lines:
                if len(row)>max(i,j,k,l) and row[k]=='Somatic' and row[l]!='Silent':
                    calls.setdefault(row[i],set()).add(row[j][:12])
    x=np.array([[k in p for k in ids] for p in calls.values()],dtype=float)
    cut=.1 if n in ['LUSC','LUAD'] else .3
    # Preserve the column-major summation order of the data frame, including ties.
    return x[st.rankdata(np.nanvar(np.asfortranarray(x),axis=1))>(1-cut)*len(x)]
def cna(n,ids,minus):
    g=pd.read_csv('build/genes.csv')
    g=g[g.chrom!='Y'].reset_index(drop=True)
    blocks={c:(s.index,s.start.values,s.end.values) for c,s in g.groupby('chrom')}
    file=Path('build')/(n+'_Merge_snp-genome_wide_snp_6'+('_minus' if minus else '')+'.tgz')
    with tarfile.open(file) as tar:
        m=next(m for m in tar if m.name.endswith('.seg.txt'))
        df=pd.read_csv(tar.extractfile(m),sep='\t',dtype={'Chromosome':str})
    df=df[df.Sample.str[13:15]=='01']
    samples={w[:12]:w for w in sorted(df.Sample.unique(),reverse=True)}
    cols={samples[i]:j for j,i in enumerate(ids)}
    x=np.zeros((len(g),len(ids)))
    alt=x.copy()
    for (sample,c),s in df[df.Sample.isin(cols)].groupby(['Sample','Chromosome']):
        if c not in blocks:continue
        ii,l,r=blocks[c];j=cols[sample];ss=s.sort_values('Start')
        a,b,y=ss.Start.values,ss.End.values,ss.Segment_Mean.values
        assert np.all(np.diff(b)>=0)
        p=np.searchsorted(b,l,side='right');q=np.searchsorted(a,r,side='left')
        one=q-p==1
        x[ii[one],j]=y[p[one]]
        for h in np.where(q-p>1)[0]:
            v=y[p[h]:q[h]]
            # Mirror getratios in CNTools. For >2 it only sorts up to the penultimate item.
            x[ii[h],j]=v.mean() if len(v)==2 else np.sort(v[:-1])[len(v)//2]
            alt[ii[h],j]=np.median(v)-x[ii[h],j]
    return filter_x(x),np.count_nonzero(abs(alt)>1e-12)
def methyl(n,ids):

    file=next(Path('build').glob(n+'_Merge_methylation*.tgz'))
    with tarfile.open(file) as tar:
        m=next(m for m in tar if m.name.endswith('data.txt'))
        f=tar.extractfile(m)
        names=f.readline().decode().strip().split('\t')
        vals=f.readline().decode().strip().split('\t')
        ix={}
        for i,(s,v) in enumerate(zip(names,vals)):
            if s[13:15]=='01' and v=='Beta_value':ix.setdefault(s[:12],i)
        use=[ix[s] for s in ids]; x=[]
        for data in pd.read_csv(f,sep='\t',header=None,usecols=[0]+use,chunksize=5000):
            data=data[data[0].str.startswith('cg')]
            x.append(data[use].values)
    m=filter_x(np.vstack(x),.03 if n=="LGG" else .30)

    return m
def multi(n):
    x,sv=get(n);ids=sv.columns
    a,c=cna(n,ids,False)
    b,d=cna(n,ids,True)
    u=mutations(n,ids)
    m=methyl(n,ids) if n!='LUAD' else np.empty((0,len(ids)))
    miss=np.isnan(m)
    m0=check(n,m,ids) if miss.any() else m
    print(n,'mutation, CN, CN-, methylation, missing, CNTools differences',len(u),len(a),len(b),len(m),miss.sum(),c,d)
    np.savez('build/'+n+'_blocks.npz',rna=x[:6151],micro=x[6151:],binary=u,cn=a,cnv=b,meth=m,legacy=m0,t=sv.values,ids=sv.columns.to_numpy(dtype=str))
    run(n,np.vstack([x,u,a,b,m]),sv).to_csv(out/(n+'_train.csv'),index=False)
    if miss.any():m=impute_rows(m,slice(None))
    y=np.vstack([u,a,b,m])
    assert np.isfinite(y).all()
    ratio=np.linalg.norm(y-y.mean(axis=1,keepdims=True))**2/np.linalg.norm(x-x.mean(axis=1,keepdims=True))**2
    z=np.vstack([x,y])
    rec=[n,len(x),len(u),len(a),len(b),len(m),int(miss.sum()),c,d,ratio]
    if miss.any():
        bad=run(n,np.vstack([x,u,a,b,m0]),sv)
        bad.to_csv(out/(n+"_as_coded.csv"),index=False)
    return z,sv,rec
if __name__=='__main__':
    for n in sys.argv[1:] or ['LUSC','GBM','LUAD','LGG']:
        x,sv,rec=multi(n)
        pd.DataFrame([rec],columns=['cohort','rna','mutation','CNA','CNV','methylation','miss','cn_median_changes','cnv_median_changes','ratio']).to_csv(out/(n+'_feature_check.csv'),index=False)
        df=run(n,x,sv)
        df.to_csv(out/(n+'_multi.csv'),index=False)
