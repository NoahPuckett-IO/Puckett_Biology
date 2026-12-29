import regions as G, numpy as np
r=np.random.default_rng(0); n=30; B=r.normal(size=(n,n)); V=B@B.T/n+np.eye(n)*.3; t=np.diag(V); D=t[:,None]+t[None]-2*V; A=r.normal(size=(n,5)); A[r.random(A.shape)<.3]=np.nan
X=G.pack(A,5); th=[0,-1]; got=G.loglik("BM",th,X,V,D); C=G.cov("BM",th,V,D); w=0
for y in A.T:
    o=np.isfinite(y); Ci=np.linalg.inv(C[np.ix_(o,o)]); e=np.ones(o.sum()); z=y[o]; b=e@Ci@e; w+=-.5*(z@Ci@z-(e@Ci@z)**2/b+np.linalg.slogdet(C[np.ix_(o,o)])[1]+np.log(b)+(o.sum()-1)*np.log(2*np.pi))
assert abs(got-w)<1e-8; print("likelihood matches brute force", got, w)
