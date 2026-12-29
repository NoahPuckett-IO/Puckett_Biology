"""Approximate planning sensitivity, no biological inputs. The exact Holm power requires a joint model."""
import numpy as np
rng=np.random.default_rng(634)
def sample(n,rho):
    t=rng.standard_t(3,(1000,n))
    r=np.minimum(.95,rho*t*t/np.mean(t*t,axis=1,keepdims=True))[:,:,None]
    x=np.sqrt(r)*rng.normal(size=r.shape)+np.sqrt(1-r)*rng.normal(size=(len(t),n,22))
    return np.mean((x.sum(2)**2/(x*x).sum(2)-1)/21,axis=1)
def sim(n,rho):return np.concatenate([sample(n,rho) for _ in range(20)])
print("n nominal_rho mean_score power_at_0.05 power_at_0.05_div_3")
for n in [10,14,18]:
    cut=np.quantile(sim(n,0),[.95,1-.05/3])
    for rho in [0,.049,.085,.15]:
        s=sim(n,rho)
        print(n,rho,*np.round([s.mean(),*(s[:,None]>=cut).mean(0)],4))

