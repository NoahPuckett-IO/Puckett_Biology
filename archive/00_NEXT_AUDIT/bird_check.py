"""Post hoc reanalysis from window summaries. Run python bird_check.py from this directory."""
import sys,zipfile,io
from pathlib import Path
import pandas as pd
import numpy as np
path='06_Reproducible_Code/tables/nets_pair_windows.csv.gz'
if len(sys.argv)>1:
    with zipfile.ZipFile(sys.argv[1]) as z: source=io.BytesIO(z.read('Biology_Findings/'+path))
else:source=Path('..')/path
D=pd.read_csv(source,compression='gzip')
rng=np.random.default_rng(20261220)
def unit(v):
    return v/np.linalg.norm(v,axis=-1,keepdims=True)
def score(x):
    return (unit(x).sum(-1)**2-1)/(x.shape[-1]-1)
def clip(x):
    m=np.median(abs(x),axis=1,keepdims=True)*4.4478
    return x.clip(-m,m)
def stats(s):
    return np.stack([s.mean(-1),np.sort(s,axis=-1)[...,:-3].mean(-1),np.median(s,axis=-1)],axis=-1)
def pairslopes(d):
    return np.array([np.polyfit(abs(h.u*2-1),h.loss,1)[0] for _,h in d.groupby(['pair','chrom']) if len(h)>=4])
d=D.loc[~D.control]
p=d.pivot(index=['pair','chrom'],columns='u',values='loss')
assert p.shape==(416,5) and (p.notna().sum(axis=1)>=4).all()
a=clip(pairslopes(d).reshape(26,16))
s=score(a)
t=stats(s)
z=np.concatenate([stats(score(a*rng.choice([-1,1],size=(500,26,16)))) for _ in range(200)])
print('Full, remove three highest within each draw, median')
print('Observed',t,'P', (1+(z>=t).sum(0))/100001)
print('Positive pair scores',sum(s>0),'of',len(s),'top three share of signed sum',sum(sorted(s)[-3:])/sum(s))
print('Leave one out range',np.percentile((s.sum()-s)/25,[0,100]))
records=d.groupby('pair')[['a','b']].first()
records['score']=s
records['positive_slopes']=(a>0).sum(1)
records['in_top_three']=records.score.rank(ascending=False)<=3
print('Exact five-window complete comparisons',len(p.dropna()),'of',len(p))
def components(h):
    w=h.dropna().to_numpy()
    low,high=w[:,0]-w[:,2],w[:,4]-w[:,2]
    return pd.Series(dict(n=len(w),low=score(low),high=score(high),mid=score((w[:,1]+w[:,3])/2-w[:,2]),both=score((low+high)/2),asymmetry=score(high-low),cross=(sum(unit(low))*sum(unit(high))-unit(low)@unit(high))/(len(w)-1)))
e=pd.DataFrame({i:components(h) for i,h in p.groupby(level=0)}).T
assert min(e.n)>=8
records=records.join(e)
records.to_csv('pair_diagnostics.csv')
print('Matched chromosomes. Equal pair weights. Pair bootstrap percentile intervals, unadjusted.')
e['high_minus_low']=e.high-e.low
e['both_minus_mid']=e.both-e.mid
ix=rng.integers(0,26,(50000,26))
for key in e.columns[1:]:
    v=e[key].to_numpy()
    print(key,round(v.mean(),5),np.round(np.percentile(v[ix].mean(1),[2.5,97.5]),5),'positive',sum(v>0))
print('Three largest contributions to W2',records.nlargest(3,'score')[['a','b','score','high','low']])
print('High end after excluding W2 top 3 (descriptive)',records[~records.in_top_three].high.mean())
print('Controls: descriptive W2 loss and net, plus high and low end loss')
for i,h in D[D.control].groupby('pair'):
    vals=[]
    for col in ['loss','net']:
        x=h.copy()
        x['loss']=x[col]
        vals.append(score(clip(pairslopes(x)[None,:])[0]))
    j=components(h.pivot(index='chrom',columns='u',values='loss'))
    print(i,h.a.iloc[0],h.b.iloc[0],np.round(vals+[j.high,j.low],4))

# Exclusion motivated by PMID 36167554, exploratory. No assertion of identical assembly versions.
mask=~records[['a','b']].isin(['TaeGut2','CalAnn1']).any(axis=1).values
b=a[mask];obs=score(b).mean()
null=np.concatenate([score(b*rng.choice([-1,1],(500,len(b),16))).mean(1) for _ in range(200)])
print('Omit pairs containing zebra finch or Anna hummingbird',len(b),obs,(1+np.sum(null>=obs))/100001)
for i,h in D[D.control].groupby('pair'):
    y=h.copy()
    y['loss']=y.net
    v=clip(pairslopes(y)[None,:])
    print('net-length control weighted numerator',h.a.iloc[0],v.size,score(v)[0]*v.size)

# Rate-only counterexample, holding each window total fixed and using a constant share per pair.
g=d.copy()
total=g.lossX+g.lossY
p0=g.groupby('pair').lossX.transform('sum')/total.groupby(g.pair).transform('sum')
assert np.allclose(g.loss,np.log((g.lossX+500)/(g.lossY+500)))
g['loss']=np.log((p0*total+500)/((1-p0)*total+500))
pred=pairslopes(g).reshape(26,16)
g['loss']=d.loss-g.loss
res=clip(pairslopes(g).reshape(26,16))
null=np.concatenate([score(res*rng.choice([-1,1],(500,26,16))).mean(1) for _ in range(200)])
print('Constant-share constructed slopes RMS vs actual raw',np.sqrt(np.mean(pred**2)),np.sqrt(np.mean(pairslopes(d)**2)))
print('Subtract constructed log ratios, clip and rescore',score(res).mean(),'nominal P',(1+sum(null>=score(res).mean()))/100001)

