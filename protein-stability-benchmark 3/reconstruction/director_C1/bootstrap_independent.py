from pathlib import Path
import pandas as pd,numpy as np,itertools
P=Path(__file__).resolve().parent; F=P.parent/'scientific_correction/results'
r=pd.read_csv(P/'independent_metrics.csv');r=r[r.sites>=10]
p=pd.read_csv(F/'matched_construct_candidates.csv');p['pair']=p.domain_ID+'|'+p.pdb_id
r=r.merge(p[['pair','family','ext_cluster']],on='pair')
rng=np.random.default_rng(98123);out=[]
for (ds,pred,inp),h in r.groupby(['dataset','predictor','input']):
 ep='raw_y' if ds=='Raw' else 'y_ext'
 q=h.pivot(index=['pair','family','ext_cluster'],columns='endpoint',values='paired_rho_delta').reset_index();q['change']=q[ep]-q.y_dom
 for cl in ['family','ext_cluster']:
  g=q.groupby(cl).change.agg(['sum','count']); n=len(g)
  if n<=5:
   indices=np.array(list(itertools.product(range(n),repeat=n)))
   how='exhaustive ordered cluster bootstrap'
  else:
   indices=rng.integers(n,size=(50000,n));how='50000 draws seed 98123'
  val=g['sum'].to_numpy()[indices].sum(axis=1)/g['count'].to_numpy()[indices].sum(axis=1)
  out.append(dict(dataset=ds,predictor=pred,input=inp,cluster=cl,nclusters=n,estimate=q.change.mean(),lo=np.quantile(val,.025),hi=np.quantile(val,.975),method=how))
pd.DataFrame(out).to_csv(P/'independent_bootstrap.csv',index=False)
print(pd.DataFrame(out).to_string(index=False))
