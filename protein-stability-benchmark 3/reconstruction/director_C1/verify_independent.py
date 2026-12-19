from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
from scipy.stats import ConstantInputWarning
warnings.filterwarnings('ignore',category=ConstantInputWarning)
P=Path(__file__).resolve().parent; R=P.parent; F=R/'scientific_correction/results'; E=R/'external_validation/results'
dom=pd.read_csv(F/'domainome_construct_sequences.csv'); e=pd.read_csv(E/'construct_inventory.csv')
dseq=dom.set_index('domain_ID').reconstructed_wt.to_dict(); esq=e.set_index('pdb_id').sequence.to_dict()
pairs=[]
for k,a in dseq.items():
 for j,b in esq.items():
  if len(a)>=len(b) and a.count(b)==1: off=a.index(b)
  elif len(a)<len(b) and b.count(a)==1: off=-b.index(a)
  else:continue
  pairs.append((k,j,off,a==b))
assert len(pairs)==16
f=pd.read_csv(F/'matched_construct_candidates.csv'); assert set(pairs)==set(f[['domain_ID','pdb_id','offset','exact']].itertuples(index=False,name=None))
d=pd.read_csv(F/'domainome_corrected_variants.csv.gz')
dm=dict(tuple(d.groupby('domain_ID')))
frozen=pd.read_csv(F/'cross_platform_matched_variants.csv.gz',low_memory=False)
published=pd.read_csv(F/'cross_platform_crossed_metrics.csv')
site_rows=[]; metrics=[]; exact_keys=[]
for dataset,fn,yp in [('Raw','Original_source_primary_variants.csv.gz','raw_y'),('Dutton','primary_variants.csv.gz','y'),('Figure3','Figure3_FoldX_paired_primary_variants.csv.gz','y')]:
 ex=pd.read_csv(E/fn); exmap=dict(tuple(ex.groupby('pdb_id')))
 for k,j,off,exact in pairs:
  if k not in dm or j not in exmap:continue
  a=dm[k]; b=exmap[j]; start=int(k.split('_')[-1]); lookup={(int(t.pos),t.pre,t.post):t for t in b.itertuples(index=False)}
  vals=[]
  for t in a.itertuples(index=False):
   idx=int(t.position)-start; pos=idx+1-off
   key=(pos,t.wt_aa,t.mut_aa)
   if key not in lookup:continue
   u=lookup[key];assert dseq[k][idx]==esq[j][pos-1]==t.wt_aa and t.Grantham==u.Grantham
   row=dict(pos=pos,wt=t.wt_aa,alt=t.mut_aa,ab=t.y,fold=getattr(u,yp),g=t.Grantham,RaSP_dom=t.RaSP,RaSP_ext=u.RaSP)
   if dataset=='Figure3':row.update(FoldX_dom=t.FoldX,FoldX_ext=u.FoldX)
   vals.append(row);exact_keys.append((dataset,k+'|'+j,pos,t.wt_aa,t.mut_aa))
  if not vals:continue
  z=pd.DataFrame(vals)
  for pred in (['RaSP','FoldX'] if dataset=='Figure3' else ['RaSP']):
   for endpoint,ep in [('y_dom','ab'),('raw_y' if dataset=='Raw' else 'y_ext','fold')]:
    q=z[np.isfinite(z[[ep,pred+'_dom',pred+'_ext']]).all(axis=1)]
    q=q[q.groupby('pos').pos.transform('size')>=10]
    for inp in ['dom','ext']:
     s=[]
     for pos,g in q.groupby('pos'):
      if len(g)<10:continue
      ar=spearmanr(g[ep],g[pred+'_'+inp]).statistic; gr=spearmanr(g[ep],g.g).statistic
      s.append((pos,len(g),ar,gr,ar-gr))
      site_rows.append(dict(dataset=dataset,pair=k+'|'+j,family=k.split('_')[-2],pred=pred,inp=inp,endpoint=endpoint,pos=pos,n=len(g),rho=ar,baseline=gr,delta=ar-gr))
     if s:
      v=np.array(s); metrics.append(dict(dataset=dataset,pair=k+'|'+j,predictor=pred,input=inp,endpoint=endpoint,sites=len(v),variants=int(v[:,1].sum()),mean_site_rho=np.nanmean(v[:,2]),grantham_site_rho=np.nanmean(v[:,3]),paired_rho_delta=np.nanmean(v[:,4])))
# Concatenated Figure3 uses distinct wt_aa_dom column; match frozen keys by external pre/post always.
assert set(exact_keys)==set(frozen[['dataset','pair','pos','pre','post']].itertuples(index=False,name=None))
assert len(exact_keys)==len(frozen)
r=pd.DataFrame(metrics); keys=['dataset','pair','predictor','input','endpoint']; check=r.merge(published,on=keys,suffixes=('_new','_old'),validate='one_to_one'); assert len(check)==len(r)==len(published)
for c in ['sites','variants','mean_site_rho','grantham_site_rho','paired_rho_delta']:
 assert np.allclose(check[c+'_new'],check[c+'_old'],rtol=0,atol=1e-12,equal_nan=True),c
r.to_csv(P/'independent_metrics.csv',index=False); print('Reconstructed all matching keys',len(frozen),'independent rows',len(r),'max delta error',np.nanmax(abs(check.paired_rho_delta_new-check.paired_rho_delta_old)),flush=True)
# paired common informative sites only; exact same finite rank sites on both endpoints, then leave-family-out.
s=pd.DataFrame(site_rows); s.to_csv(P/'independent_site_metrics.csv.gz',index=False); out=[];loo=[]
for (ds,pred,inp),v in s.groupby(['dataset','pred','inp']):
 ep='raw_y' if ds=='Raw' else 'y_ext'; w=v.pivot(index=['pair','family','pos','n'],columns='endpoint',values='delta').reset_index(); w=w.dropna(subset=['y_dom',ep]);
 for min_n in [10,15,19]:
  ww=w[w.n>=min_n]; counts=ww.groupby('pair').size(); ww=ww[ww.pair.isin(counts[counts>=10].index)]
  t=ww.groupby(['pair','family'])[['y_dom',ep]].mean().reset_index(); t['change']=t[ep]-t.y_dom
  if not len(t):continue
  out.append(dict(dataset=ds,predictor=pred,input=inp,min_substitutions=min_n,pairs=len(t),families=t.family.nunique(),sites=len(ww),variants=ww.n.sum(),abundance=t.y_dom.mean(),folding=t[ep].mean(),difference=t.change.mean(),positive_pairs=(t.change>0).sum()))
  if min_n==10:
   for fam in sorted(t.family.unique()):
    h=t[t.family!=fam];loo.append(dict(dataset=ds,predictor=pred,input=inp,omit_family=fam,pairs=len(h),delta=h.change.mean()))
pd.DataFrame(out).to_csv(P/'common_site_sensitivity.csv',index=False);pd.DataFrame(loo).to_csv(P/'leave_family_out.csv',index=False)
print(pd.DataFrame(out).to_string(index=False),flush=True)
