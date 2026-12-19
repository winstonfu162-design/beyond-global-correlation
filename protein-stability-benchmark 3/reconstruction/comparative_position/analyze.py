from pathlib import Path
import pandas as pd, numpy as np, scipy, scipy.stats as st, zipfile, json, platform
P=Path(__file__).resolve().parent; O=P/'results'; O.mkdir(exist_ok=True)
rng=np.random.default_rng(20261216)
def read(n,cols):
 z=zipfile.ZipFile(next((P/'raw').glob(f'*Table_{n}*')))
 with z.open(z.namelist()[0]) as f: return pd.read_csv(f,sep='\t',usecols=cols,low_memory=False)
a=read(5,['domain_ID','uniprot_ID','uniprot_ID_mutation','aa_seq','scaled_fitness','scaled_fitness_sigma','RaSP','FoldX','rsasa'])
b=read(2,['domain_ID','uniprot_ID','position','wt_aa','mut_aa','aa_seq','normalized_fitness','normalized_fitness_sigma'])
a['length']=a.aa_seq.str.len(); inv=a.groupby('domain_ID').agg(length=('length','max'),uniprot=('uniprot_ID','first'),source_rows=('domain_ID','size')).reset_index()
inv['family']=inv.domain_ID.str.split('_').str[-2]
m=a.uniprot_ID_mutation.str.extract(r'^([^_]+)_([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$')
a[['accession','wt_aa','position','mut_aa']]=m
a.position=pd.to_numeric(a.position)
report={'table5_rows':len(a),'table2_rows':len(b)}
a=a[(a.accession==a.uniprot_ID)&(a.wt_aa!=a.mut_aa)].copy()
report['canonical_missense_table5']=len(a)
keys=['domain_ID','uniprot_ID','position','wt_aa','mut_aa']
report['duplicate_missense_rows_table5']=int(a.duplicated(keys,False).sum())
# Exclude ambiguous duplicates conservatively; no arbitrary row selection.
a=a[~a.duplicated(keys,False)]
b=b.dropna(subset=['position','wt_aa','mut_aa'])
assert not b.duplicated(keys).any()
d=a.merge(b,on=keys,how='left',validate='one_to_one',indicator=True,suffixes=('','_t2'))
report['unmatched_table2']=int((d._merge!='both').sum())
report['sequence_disagreement']=int(((d._merge=='both')&(d.aa_seq!=d.aa_seq_t2)).sum())
d=d[(d._merge=='both')&(d.aa_seq==d.aa_seq_t2)].copy()
start=d.domain_ID.str.split('_').str[-1].astype(int)
# Revert every mutant sequence to a construct WT; require identical reconstructed sequence per construct.
wt=[]; alt_ok=[]
for seq,p,s,w,t in zip(d.aa_seq,d.position,start,d.wt_aa,d.mut_aa):
 i=int(p)-s; ok=0<=i<len(seq) and seq[i]==t
 alt_ok.append(ok);wt.append(seq[:i]+w+seq[i+1:] if ok else '')
d['alt_ok']=alt_ok; d['reconstructed_wt']=wt
report['wrong_alt_or_offset']=int((~d.alt_ok).sum())
d=d[d.alt_ok].copy()
conflicts=d.groupby('domain_ID').reconstructed_wt.nunique(); report['constructs_inconsistent_wt']=conflicts[conflicts>1].to_dict()
d=d[~d.domain_ID.isin(conflicts[conflicts>1].index)]
diff=(d.scaled_fitness-d.normalized_fitness).abs(); report['max_abs_normalized_score_difference']=float(diff.max()); report['finite_score_mismatch_gt_1e-5']=int((diff>1e-5).sum())
sig=(d.scaled_fitness_sigma-d.normalized_fitness_sigma).abs();report['max_abs_sigma_difference']=float(sig.max());report['finite_sigma_mismatch_gt_1e-5']=int((sig>1e-5).sum())
d=d[diff<=1e-5].copy()
d['y']=-d.scaled_fitness;d['sigma']=d.scaled_fitness_sigma;d['position']=d.position.astype(int);d['family']=d.domain_ID.str.split('_').str[-2]
g=pd.read_csv(P/'Grantham_matrix.csv',index_col=0).stack()
d['Grantham']=[g.loc[(w,t)] for w,t in zip(d.wt_aa,d.mut_aa)]
report['verified_finite_outcome_missense']=len(d)
report['matched_both_predictors']=int(np.isfinite(d[['RaSP','FoldX']]).all(axis=1).sum())
print(json.dumps(report,indent=2),flush=True)
(O/'input_audit.json').write_text(json.dumps(report,indent=2))
cols=['domain_ID','uniprot_ID','family','position','wt_aa','mut_aa','length','y','sigma','RaSP','FoldX','Grantham','rsasa']
d=d[cols].copy()
def site_stats(data,p):
 z=data[['domain_ID','position','y',p,'Grantham']].copy().rename(columns={p:'x'})
 z['n']=1;z['xx']=z.x*z.x;z['yy']=z.y*z.y;z['xy']=z.x*z.y
 k=['domain_ID','position'];group=z.groupby(k,sort=False)
 for c in ['x','y','Grantham']:
  z['r'+c]=group[c].rank(method='average')
 for v in ['rx','ry','rGrantham']:
  z[v+'2']=z[v]**2
 z['rxy']=z.rx*z.ry;z['rgy']=z.rGrantham*z.ry
 a=z.groupby(k,sort=False).mean(numeric_only=True);a['n']=group.size()
 a['vx']=(a.xx-a.x*a.x).clip(lower=0);a['vy']=(a.yy-a.y*a.y).clip(lower=0);a['cov']=a.xy-a.x*a.y
 with np.errstate(divide='ignore',invalid='ignore'):
  a['rankrho']=(a.rxy-a.rx*a.ry)/np.sqrt((a.rx2-a.rx**2)*(a.ry2-a.ry**2))
  a['grantham_rho']=(a.rgy-a.rGrantham*a.ry)/np.sqrt((a.rGrantham2-a.rGrantham**2)*(a.ry2-a.ry**2))
 a.loc[~np.isfinite(a.rankrho),'rankrho']=np.nan;a.loc[~np.isfinite(a.grantham_rho),'grantham_rho']=np.nan
 a['rank_delta']=a.rankrho-a.grantham_rho
 return a.reset_index()[['domain_ID','position','n','x','y','vx','vy','cov','rankrho','grantham_rho','rank_delta']]
def metrics(s):
 x=s.x.to_numpy();y=s.y.to_numpy();vx=s.vx.mean();vy=s.vy.mean();cv=s['cov'].mean()
 bx=np.var(x);by=np.var(y);bc=np.mean((x-x.mean())*(y-y.mean()));den=np.sqrt((bx+vx)*(by+vy))
 def div(a,b): return a/b if b>1e-14 else np.nan
 return dict(sites=len(s),variants=int(s.n.sum()),total=div(bc+cv,den),between_component=div(bc,den),within_component=div(cv,den),between_r=div(bc,np.sqrt(bx*by)),within_r=div(cv,np.sqrt(vx*vy)),observed_position_variance=div(by,by+vy),predicted_position_variance=div(bx,bx+vx),mean_site_rho=s.rankrho.mean(),grantham_site_rho=s.grantham_rho.mean(),paired_rho_delta=s.rank_delta.mean(),rank_sites=int(s.rankrho.notna().sum()),paired_rank_sites=int(s.rank_delta.notna().sum()))
allstats=[];primary_sites=[];coverage=[];sam_data=None
for mode,preds in [('paired',['RaSP','FoldX']),('RaSP_only',['RaSP']),('FoldX_only',['FoldX'])]:
 q=d[np.isfinite(d[preds]).all(axis=1)].copy()
 for threshold in ([5,10,15] if mode=='paired' else [10]):
  c=q.groupby(['domain_ID','position']).y.transform('size');t=q[c>=threshold].copy()
  n=t.groupby('domain_ID').position.nunique(); elig=inv.copy();elig['sites']=elig.domain_ID.map(n).fillna(0).astype(int);elig['eligible']=(elig.sites>=30)&(elig.sites>=.5*elig.length);elig['threshold']=threshold;elig['mode']=mode;coverage.append(elig)
  t=t[t.domain_ID.isin(elig.loc[elig.eligible,'domain_ID'])]
  print(mode,threshold,len(t),t.domain_ID.nunique(),flush=True)
  for p in preds:
   s=site_stats(t,p); r=pd.DataFrame([{'domain_ID':i,**metrics(v)} for i,v in s.groupby('domain_ID')]);r['predictor']=p;r['mode']=mode;r['threshold']=threshold;allstats.append(r)
   if mode=='paired' and threshold==10:
    s['predictor']=p;primary_sites.append(s)
  if mode=='paired' and threshold==10:
   sam_data=t[t.family=='PF00536'].copy();sam_data.to_csv(O/'SAM_matched_variants.csv',index=False)
   # All matched reduced input is reproducible from raw authoritative files.
   t.to_csv(O/'paired_variants.csv.gz',index=False,compression={'method':'gzip','mtime':0})
covers=pd.concat(coverage);covers.to_csv(O/'coverage.csv',index=False)
r=pd.concat(allstats).merge(inv[['domain_ID','uniprot','family','length']],on='domain_ID');r.to_csv(O/'domain_metrics.csv',index=False)
s=pd.concat(primary_sites);s.to_csv(O/'site_metrics.csv.gz',index=False,compression={'method':'gzip','mtime':0})
p=r[(r['mode']=='paired')&(r.threshold==10)].copy()
assert np.allclose(p.total,p.between_component+p.within_component,equal_nan=True,atol=1e-12)
# Verify direct weighted Pearson from matched raw points for all domains.
t=pd.read_csv(O/'paired_variants.csv.gz'); checks=[]
for domain,v in t.groupby('domain_ID'):
 w=1/v.groupby('position').y.transform('size').to_numpy();w/=w.sum();y=v.y.to_numpy()
 for pred in ['RaSP','FoldX']:
  x=v[pred].to_numpy();xc=x-np.sum(w*x);yc=y-np.sum(w*y);corr=np.sum(w*xc*yc)/np.sqrt(np.sum(w*xc*xc)*np.sum(w*yc*yc));expected=p[(p.domain_ID==domain)&(p.predictor==pred)].total.iloc[0];checks.append(abs(corr-expected))
report['max_independent_weighted_pearson_error']=float(np.max(checks));assert np.max(checks)<1e-10
(O/'input_audit.json').write_text(json.dumps(report,indent=2))
summ=[];bs=[]
metrics_cols=['total','between_component','within_component','between_r','within_r','observed_position_variance','predicted_position_variance','mean_site_rho','grantham_site_rho','paired_rho_delta']
r['between_minus_within']=r.between_component-r.within_component
metrics_cols+=['between_minus_within']
for (mode,threshold,pred),v in r.groupby(['mode','threshold','predictor']):
 for k in metrics_cols:
  summ.append(dict(mode=mode,threshold=threshold,predictor=pred,metric=k,domains=v[k].count(),mean=v[k].mean(),median=v[k].median(),equal_family_median=v.groupby('family')[k].mean().median()))
  if mode=='paired' and threshold==10:
   for cluster in ['family','uniprot']:
    ag=v.groupby(cluster)[k].agg(['sum','count']); idx=rng.integers(len(ag),size=(5000,len(ag))); sums=ag['sum'].to_numpy()[idx].sum(axis=1); counts=ag['count'].to_numpy()[idx].sum(axis=1); lo,hi=np.quantile(sums/counts,[.025,.975]); bs.append(dict(predictor=pred,metric=k,cluster=cluster,n_clusters=len(ag),estimate=v[k].mean(),lo=lo,hi=hi))
pd.DataFrame(summ).to_csv(O/'summary.csv',index=False);pd.DataFrame(bs).to_csv(O/'cluster_bootstrap.csv',index=False)
p=r[(r['mode']=='paired')&(r.threshold==10)]
p[p.family=='PF00536'].to_csv(O/'SAM_domain_metrics.csv',index=False)
# Conditional within-site label permutation and independent measurement-noise perturbation.
stress=[];sb=[]
for (domain,pred),ss in s[s.domain_ID.str.contains('_PF00536_')].groupby(['domain_ID','predictor']):
 v=sam_data[sam_data.domain_ID==domain]; perms=[]; pert=[]; pcov=[]; pv=[]
 for _,g in v.groupby('position'):
  x=g[pred].to_numpy();y=g.y.to_numpy();sig=g.sigma.to_numpy();xr=st.rankdata(x);yr=st.rankdata(y);xr=xr-xr.mean();yr=yr-yr.mean();den=np.linalg.norm(xr)*np.linalg.norm(yr)
  if den>0:
   order=np.argsort(rng.random((1000,len(x))),axis=1);perms.append((xr[order]@yr)/den)
  if np.all(np.isfinite(sig)) and np.all(sig>=0) and np.linalg.norm(xr)>0:
   yy=y+rng.normal(size=(500,len(y)))*sig
   rr=st.rankdata(yy,axis=1);rr-=rr.mean(axis=1,keepdims=True)
   pert.append((rr@xr)/(np.linalg.norm(rr,axis=1)*np.linalg.norm(xr)))
  if np.all(np.isfinite(sig)) and np.all(sig>=0):
   yy=y+rng.normal(size=(500,len(y)))*sig; yc=yy-yy.mean(axis=1,keepdims=True);pcov.append(np.mean(yc*(x-x.mean()),axis=1));pv.append(np.mean(yc**2,axis=1))
 obs=ss.rankrho.mean(); pm=np.mean(perms,axis=0);pn=np.nanmean(pert,axis=0)
 for kind,vals in [('label_permutation',pm),('sigma_perturbation_rank',pn),('sigma_perturbation_within_r',np.mean(pcov,axis=0)/np.sqrt(ss.vx.mean()*np.mean(pv,axis=0)))]:
  stress.append(dict(domain_ID=domain,predictor=pred,kind=kind,observed_rank=obs,observed_within_r=metrics(ss)['within_r'],simulation_mean=np.mean(vals),lo=np.quantile(vals,.025),hi=np.quantile(vals,.975),sites=len(perms) if kind=='label_permutation' else (len(pert) if 'rank' in kind else len(pcov))))
 idx=rng.integers(len(ss),size=(5000,len(ss))); x=ss.x.to_numpy()[idx];y=ss.y.to_numpy()[idx]; bx=x.var(axis=1);by=y.var(axis=1);bc=np.mean((x-x.mean(axis=1,keepdims=True))*(y-y.mean(axis=1,keepdims=True)),axis=1);vx=ss.vx.to_numpy()[idx].mean(axis=1);vy=ss.vy.to_numpy()[idx].mean(axis=1);cv=ss['cov'].to_numpy()[idx].mean(axis=1);den=np.sqrt((bx+vx)*(by+vy))
 for kind,vals in [('between_component',bc/den),('within_component',cv/den),('mean_site_rho',np.nanmean(ss.rankrho.to_numpy()[idx],axis=1)),('paired_rho_delta',np.nanmean(ss.rank_delta.to_numpy()[idx],axis=1))]:
  sb.append(dict(domain_ID=domain,predictor=pred,metric=kind,estimate=metrics(ss)[kind],lo=np.quantile(vals,.025),hi=np.quantile(vals,.975)))
pd.DataFrame(stress).to_csv(O/'SAM_stress_tests.csv',index=False);pd.DataFrame(sb).to_csv(O/'SAM_site_bootstrap.csv',index=False)
(O/'software.json').write_text(json.dumps({'python':platform.python_version(),'pandas':pd.__version__,'numpy':np.__version__,'scipy':scipy.__version__,'seed':20261216},indent=2))
print('DONE',flush=True)
