"""Offline companion. No fetching. Run selftest first. Run design only after both stages.
Use review only after frozen opening. See READ_FIRST.md for conditions."""
import sys
import pandas as pd
import numpy as np
from pathlib import Path

def holm(p):
    p=np.asarray(p,float)
    assert np.isfinite(p).all() and ((p>=0)&(p<=1)).all()
    i=p.argsort()
    r=np.empty_like(p)
    r[i]=np.minimum(1,np.maximum.accumulate(p[i]*np.arange(len(p),0,-1)))
    return r

def part(x):
    x=np.array(x,float)
    if len(x)<2 or not np.isfinite(x).all() or x@x==0:
        raise ValueError("Undefined chromosome component. Review availability before interpretation.")
    n=len(x)
    return n*((x.sum()**2/(x@x))-1)/(n-1),n

def diff(mat,idx):
    # row per species pair, columns numerator and denominator for both statistics
    a,b,c,d=mat[idx].sum(axis=-2).T
    return a/b-c/d

def compare(A,B,label):
    if set(A)!=set(B) or len(A)<10:raise ValueError('Insufficient or mismatched paired sample')
    m=np.array([(*part(A[k]),*part(B[k])) for k in sorted(A)])
    j=np.arange(len(m))
    picks=np.random.default_rng(209).choice(j,(20000,len(j)),replace=True)
    b=diff(m,picks)
    print(label,'n',len(j),'contrast',diff(m,j),'percentiles',np.percentile(b,[2.5,97.5]),'one-sided bootstrap tail',(1+sum(b<=0))/(1+len(b)))

def layout(d):
    p=d.pivot(index=['pair','chrom'],columns='u',values='loss').reindex(columns=[0,.25,.5,.75,1])
    valid=p.notna().sum(axis=1)
    def keep(m):
        g=p.loc[m]
        return g.loc[g.groupby(level=0).transform('size')>=8]
    return keep(valid>=4),keep(valid==5)

def slopes(p):
    result={}
    for (k,c),r in p.iterrows():
        h=r.dropna()
        result.setdefault(k,{})[int(c[3:])]=np.polyfit(abs(2*h.index.to_numpy() - 1),h.values,1)[0]
    for d in result.values():
        cap=4.4478*np.median(np.abs(list(d.values())))
        for k in d:d[k]=np.clip(d[k],-cap,cap)
    return result

def secondary(p,q):
    T,I={},{}
    for k,h in q.groupby(level=0):
        a,b,c,d,e=h.values.T
        T[k]=(a+e)/2-c
        I[k]=(b+d)/2-c
    compare(T,I,'M2b')
    # hg38 size order, eight longest chr1-8 and shortest 15-22
    z=slopes(p)
    L={k:[v for c,v in h.items() if c<=8] for k,h in z.items()}
    S={k:[v for c,v in h.items() if c>=15] for k,h in z.items()}
    compare(L,S,'M6')

def main(folder,mode):
    folder=Path(folder)
    D=pd.read_csv(folder/'mammal_pair_windows.csv.gz')
    sel=pd.read_csv(folder/'mammal_selection.csv')
    assert D.control.dtype==bool and not D.duplicated(['pair','chrom','u']).any()
    assert set(D.chrom)=={'chr'+str(i) for i in range(1,23)}
    assert set(D.u)=={0,.25,.5,.75,1}
    for row in D[['pair','a','b','control']].drop_duplicates().itertuples():
        q=sel.loc[row.pair]
        assert (row.a,row.b,row.control)==(q.a,q.b,q.role=='control')
    assert set(sel.role)=={'test','control'}
    tests=sel[sel.role=='test'][['a','b']].values.flatten()
    assert len(set(tests))==len(tests)
    assert not set(tests)&{'CanFam4','CanFam6','Mm10','Mm39','Rn6','Rn7'}
    print("Shared test and control assembly codes (possible by design)",sorted(set(tests)&set(sel[sel.role=='control'][['a','b']].values.flatten())))
    # This only checks summaries. Check stage files and request logs separately.
    for flag,n in [(True,3),(False,10)]:
        p,q=layout(D[D.control==flag])
        counts=[x.index.get_level_values(0).nunique() for x in [p,q]]
        print('controls' if flag else 'test','M1 and M2a usable counts',counts)
        if min(counts)<n:raise ValueError('Too few usable pairs for joint review')
    if mode=='design':return
    out=pd.read_csv(folder/'mammal_test.csv').set_index('test')
    for name in ['C loss','C terminal loss contrast']:
        r=out.loc[name]
        if not (r.pairs>=3 and .05<=r.p<=1):raise ValueError('Loss control failed or missing. Do not interpret loss.')
    labs=['M1 loss','M2a terminal loss contrast','M4 inheritance across chromosome halves']
    assert (out.loc[labs[:2],'pairs']>=10).all()
    assert np.isfinite(out.loc[labs[-1],'r'])
    print('Holm adjusted',dict(zip(labs,holm(out.loc[labs,'p']))))
    secondary(p,q)

def check():
    assert np.allclose(holm([.03,.001,.02]),[.04,.003,.04])
    x=np.array([[2,2,0,2],[0,2,2,2],[0,2,0,2]])
    assert np.isclose(diff(x,[0,0,1]),1/3) and diff(x,[0,1])==0
    assert np.isclose(part([1,1,1])[0],3)
    print('Holm and duplicate-draw tests passed')
    rng=np.random.default_rng(557)
    d=pd.DataFrame([(i,'chr'+str(c),u,rng.normal()) for i in range(12) for c in range(1,23) for u in (0,.25,.5,.75,1)],columns=['pair','chrom','u','loss'])
    p,q=layout(d)
    assert len(p)==len(q)==264
    secondary(p,q)
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        allpairs=pd.concat([d,d[d.pair<3].assign(pair=lambda x:x.pair+12)])
        allpairs['control']=allpairs.pair>=12
        allpairs['a']='x'+allpairs.pair.astype(str)
        allpairs['b']='y'+allpairs.pair.astype(str)
        sel=allpairs.groupby('pair')[['a','b']].first()
        sel['role']=np.where(sel.index>=12,'control','test')
        sel.to_csv(folder/'mammal_selection.csv',index=False)
        allpairs.to_csv(folder/'mammal_pair_windows.csv.gz',index=False)
        labs=['C loss','C terminal loss contrast','M1 loss','M2a terminal loss contrast','M4 inheritance across chromosome halves']
        table=pd.DataFrame(dict(test=labs,pairs=[3,3,12,12,12],p=[.9,.7,.03,.001,.02],r=[0,0,0,0,.6]))
        table.to_csv(folder/'mammal_test.csv',index=False)
        main(folder,'design')
        main(folder,'review')
        table.loc[0,'p']=.01
        table.to_csv(folder/'mammal_test.csv',index=False)
        try: main(folder,'review')
        except ValueError as e: assert 'control failed' in str(e)
        else:raise AssertionError('Control fail missed')
    print('Synthetic only. No mammal measurements read. Failed-control check passed.')
if __name__=='__main__':
    if sys.argv[1:]==['selftest']:check()
    elif len(sys.argv)==3 and sys.argv[1] in ['design','review']: main(sys.argv[2],sys.argv[1])
    else:raise SystemExit('selftest OR design <tables_folder> OR review <tables_folder>')

