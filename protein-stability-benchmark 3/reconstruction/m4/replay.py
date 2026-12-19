"""Replay five primary cohorts from the exact eligible variant rows; no model inference."""
from pathlib import Path
import sys,pandas as pd,numpy as np
R=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(R/'scientific_correction'))
from common import site_stats,metrics
S=R/'m4/support/Table1_cohort_metrics.csv'
out=[]
for label,fn,ps in [('Abundance','scientific_correction/results/domainome_corrected_variants.csv.gz',['FoldX','RaSP']),('Folding (original)','external_validation/results/Original_source_primary_variants.csv.gz',['RaSP']),('Folding (Figure 3)','external_validation/results/Figure3_FoldX_paired_primary_variants.csv.gz',['FoldX','RaSP'])]:
 d=pd.read_csv(R/fn)
 if label!='Abundance':
  d=d.rename(columns={'pdb_id':'domain_ID','pos':'position'})
  if label=='Folding (original)':d['y']=d.raw_y
 for pred in ps:
  st=site_stats(d,pred);v=pd.DataFrame([metrics(h) for _,h in st.groupby('domain_ID')])
  res={'cohort':label,'predictor':pred,'constructs':len(v),'sites':v.sites.sum(),'variants':v.variants.sum(),'total':v.total.mean(),'between':v.between_component.mean(),'within':v.within_component.mean(),'rho':v.mean_site_rho.mean(),'grantham':v.grantham_site_rho.mean(),'delta':v.paired_rho_delta.mean()}
  out.append(res)
a=pd.DataFrame(out);b=pd.read_csv(S);q=a.merge(b,on=['cohort','predictor'],suffixes=('_new','_old'))
assert len(q)==5
for c in ['constructs','sites','variants','total','between','within','rho','grantham','delta']:
 assert np.allclose(q[c+'_new'],q[c+'_old'],atol=1e-10,rtol=0),c
print(a.to_string(index=False));print('PASS: all 45 cohort count/statistic fields reproduced within 1e-10.')
