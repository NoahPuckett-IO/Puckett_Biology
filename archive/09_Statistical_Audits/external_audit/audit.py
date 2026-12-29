"""Exploratory audit. python audit.py <zip>. Requires numpy scipy pandas. No archive code executed."""
import sys,zipfile,io,gzip
import pandas as pd,numpy as np
from scipy.optimize import minimize
from scipy.stats import pearsonr,spearmanr
z=zipfile.ZipFile(sys.argv[1])
def data(n):
    b=z.read(next(x for x in z.namelist() if x.endswith('/'+n)))
    return io.BytesIO(gzip.decompress(b) if n.endswith('.gz') else b)
def tab(n):return pd.read_csv(data(n+'.csv'))
rng=np.random.default_rng(2342)
c=tab('components')
def meta(c):
    y=c.shared/(c.shared+c.specific)
    v=((c.hi-c.lo)/3.92)**2
    w=1/v
    q=w@((y-np.average(y,weights=w))**2)
    tau=max(0,(q-len(y)+1)/(sum(w)-w@w/sum(w)))
    w=1/(v+tau)
    return np.average(y,weights=w)+np.array([0,-1.96,1.96])/np.sqrt(sum(w))
print("Groups pairs pooled lo hi",len(c),c.pairs.sum(),meta(c))
print("Equal, pair weighted, drop groups under 20",c.share.mean(),np.average(c.share,weights=c.pairs),meta(c[c.pairs>=20]))
print("leave-one-group-out range",np.percentile([meta(c.drop(i))[0] for i in c.index],[0,100]))
s=pd.read_csv(data("first_study/data/species.csv.gz"))
lookup=dict(zip(s.taxid,s.species))
pairs=tab("episodic_pairs_named")
def frames(a,b):
    keys=sorted(a.keys()&b.keys())
    if len(keys)<30:return []
    def adj(d):
        from itertools import groupby
        out={}
        for ch,it in groupby(sorted((*d[k],k) for k in keys),lambda t:t[0]):
            h=list(it)
            if h[-1][1]<=h[0][1]:continue
            for (_,p,i),(_,q,j) in zip(h,h[1:]):
                if q-p>=1000:out[tuple(sorted((i,j)))]=(ch,np.log(q-p),abs((p+q-2*h[0][1])/(h[-1][1]-h[0][1])-1))
        return out
    A,B=adj(a),adj(b)
    d={}
    for k in sorted(A.keys()&B.keys()):
        u,l,x=A[k];v,m,y=B[k]
        d.setdefault(u,{}).setdefault(v,[]).append([m-l,(l+m)/2,(x+y)/2])
    return [np.array(max(t.values(),key=len)) for t in d.values()]
def calc(fr):
    if not fr:return
    residual=np.concatenate([r[:,0]-np.median(r[:,0]) for r in fr])
    scale=np.mean(np.clip(residual,*np.quantile(residual,[.05,.95]))**2)
    if scale<=.0001:return
    vals=[]
    for r in fr:
        y,l,x=r.T
        if len(x)<8 or x.std()<.1:continue
        y=np.clip(y,*np.quantile(y,[.05,.95]))
        def center(t):
            t=t-t.mean()
            return t-l*(l@t)/(l@l)
        l=l-l.mean()
        X,Y=center(x),center(y)
        b=X@Y/(X@X)
        v=sum((Y-X*b)**2)/((len(x)-3)*(X@X))
        vals.append((b,v))
    if len(vals)<4:return
    b,v=np.array(vals).T
    return b/np.sqrt(scale),np.maximum(v,.1*np.median(v))/scale
def fit(P,f):
    # integrate over zero-centred shared shift using a diagonal plus rank-one covariance
    y,v=np.concatenate(P,axis=1)
    idx=np.repeat(np.arange(len(P)),[len(x) for x,_ in P])
    def cost(t):
        a,b=np.exp(t)
        w=1/(b+v*f)
        agg=lambda x:np.bincount(idx,weights=x)
        h=1+a*agg(w)
        return (np.log(h).sum()-np.log(w).sum()+w@(y*y)-a*((agg(w*y)**2)/h).sum())
    res=minimize(cost,[-1,-1],method="Nelder-Mead",options={'maxiter':600})
    if not res.success:raise RuntimeError(res.message)
    return 1/(1+np.exp(res.x[1]-res.x[0]))
def signcheck(P):
    # equal-weight pairs. Expected matching sign fraction for independent fair signs is 1/2.
    n=np.array([len(x) for x,v in P])
    obs=np.array([sum(x>0) for x,v in P])
    score=lambda k:np.mean(1-2*k*(n-k)/(n*(n-1)),axis=-1)
    sim=score(rng.binomial(n,.5,size=(10000,len(n))))
    return float(round(score(obs),4)),float(round((1+sum(sim>=score(obs)))/10001,5))
allp=[]
print("group, n used, archived n, original share, refits for sampling variance x0/.5/1/1.5, sign agreement and P")
for g in ['fishes','fishes_new','birds','birds_new','mammals','mammals_new','squamates','amphibians']:
    D={}
    for line in data(g+'.genes.tsv.gz'):
        if line.count(b'\t')!=7:continue
        t,gid,key,label,ch,x,y,_=line.decode().rstrip('\r\n').split('\t')
        if not (x.isdigit() and y.isdigit() and t.isdigit() and ch) or int(t) not in lookup:continue
        if not ch.startswith('NC_') or label in ('','Un','MT') or '|' in label:continue
        d=D.setdefault(int(t),{})
        k=key
        if k not in d:d[k]=(ch,(int(x)+int(y))/2,gid)
        elif d[k] and d[k][-1]!=gid:d[k]=None
    D={k:{u:v[:2] for u,v in d.items() if v} for k,d in D.items()}
    byname={}
    for tax in sorted(D):
        name=lookup[tax]
        if len(D[tax])>len(byname.get(name,{})):byname[name]=D[tax]
    D=byname
    P=[]
    for r in pairs[pairs.group==g].itertuples():
        h=calc(frames(D.get(r.a,{}),D.get(r.b,{})))
        if h:P.append(h)
        else:print("lost",r.a,r.b)
    if not P:print(g,"no matches");continue
    a=c[c.group==g].iloc[0]
    print(g,len(P),a.pairs,round(a.share,3),np.round([fit(P,f) for f in [0,.5,1,1.5]],3),signcheck(P))
    allp+=P
print("pooled sign",len(allp),signcheck(allp))

print("Non-strict predictions, full r, rank, size-adjusted, family means adjusted, leave-one-family-out adjusted range")
metaS=s.drop_duplicates('species').set_index("species")
for g,d in tab("cross_set_species").groupby("group"):
    h=tab("trait_species")
    d=d.merge(h[h.group==g+"_new"],on="species",validate="1:1")
    d['family']=d.species.str.replace('_',' ').map(metaS.family)
    print("species overlap old vs new",len(set(h[h.group==g].species)&set(h[h.group==g+'_new'].species)))
    print(g,len(d),d.family.isna().sum(),"missing family")
    def partial(d):
        X=np.column_stack([np.ones(len(d)),d['size']])
        Y=d[['predicted','observed']].values
        return np.corrcoef((Y-X@np.linalg.lstsq(X,Y,rcond=None)[0]).T)[0,1]
    fam=d.groupby('family').mean(numeric_only=True)
    print(len(fam),np.round([d.predicted.corr(d.observed),spearmanr(d.predicted,d.observed).statistic,partial(d),partial(fam),*np.percentile([partial(d[d.family!=f]) for f in fam.index],[0,100])],3))
    # simpler test using family means from original set versus new species, size residuals fitted separately
    u=h[h.group==g].copy()
    u['family']=u.species.str.replace('_',' ').map(metaS.family)
    def residual(v):
        return (v.E-np.polyval(np.polyfit(v['size'],v.E,1),v['size'])).groupby(v.family).mean()
    j=pd.concat([residual(u),residual(d[~d.species.isin(u.species)])],axis=1).dropna()
    print("between-set size-adjusted family index",len(j),j.iloc[:,0].corr(j.iloc[:,1]))

