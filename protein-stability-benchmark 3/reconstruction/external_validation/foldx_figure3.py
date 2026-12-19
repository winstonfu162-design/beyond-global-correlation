from pathlib import Path
import pandas as pd,numpy as np,scipy.stats as st,zipfile,hashlib,json
P=Path(__file__).resolve().parent; R=P/'raw';O=P/'results'
rng=np.random.default_rng(20261217)
z=zipfile.ZipFile(R/'Contents.zip'); f=zipfile.ZipFile(R/'Data_tables_for_figs.zip'); name=next(i for i in f.namelist() if i.endswith('/dG_site_feature_Fig3.csv') and not i.startswith('__MACOSX'))
raw=f.read(name);assert raw==z.read('Data/Rocklin/Data_tables_for_figs/dG_site_feature_Fig3.csv')
t=pd.read_csv(f.open(name)); e=pd.read_csv(O/'verified_matched_variants.csv.gz')
inv=pd.read_csv(O/'construct_inventory.csv').set_index('pdb_id'); records=[]; audit=[]
rocklin={}
for file in z.namelist():
 if file.startswith('Output/Aligned_dfs/Rocklin2_') and file.endswith('.csv'):
  b=pd.read_csv(z.open(file))
  for id,v in b.groupby('pdb_id'):rocklin.setdefault(id,[]).append((file,v))
# Direct exact WT mapping between figure 3 and Dutton sequence, independent of foldx.
for id,v in e.groupby('pdb_id'):
 a=t[t.pdb_name==id+'.pdb']; row={'pdb_id':id,'fig3_sites':a.pos.nunique(),'dutton_variants':len(v)}
 if len(a)==0: row['reason']='no_exact_figure3_name'; audit.append(row);continue
 if a.pos.duplicated().any():row['reason']='duplicate_fig3_pos';audit.append(row);continue
 q=v.merge(a[['pos','wt_aa']+[x for x in a if x.startswith('ddg_')]],on='pos',how='inner',validate='many_to_one')
 q=q[q.pre==q.wt_aa].copy(); q['fig3_y']=[-r['ddg_'+r['post']] for _,r in q.iterrows()]
 row['source_matches']=int(np.isclose(q.y,q.fig3_y,atol=1e-5,rtol=0).sum());row['source_wt_matches']=len(q);row['source_max_abs_difference']=float((q.y-q.fig3_y).abs().max()) if len(q) else None
 # foldx eligibility independent of outcomes, except direct data-source concordance.
 candidates=rocklin.get(id,[])
 if len(candidates)!=1:row['reason']='not_unique_accession';audit.append(row);continue
 file,b=candidates[0]; acc=file.split('Rocklin2_')[-1].split('.')[0]
 b=b[['res','mut_from']].drop_duplicates()
 if b.res.duplicated().any():row['reason']='ambiguous_aligned_WT';audit.append(row);continue
 mapping=dict(zip(a.pos,a.wt_aa)); offsets=[]
 for offset in range(int(b.res.min()-a.pos.max()),int(b.res.max()-a.pos.min())+1):
  if all(mapping.get(res-offset)==wt for res,wt in zip(b.res,b.mut_from)):offsets.append(offset)
 if len(offsets)!=1:row['reason']='not_unique_exact_offset';audit.append(row);continue
 offset=offsets[0]; row['offset']=offset;row['accession']=acc
 pipe='Output/Aligned_dfs/pipeline_'+acc+'.csv'
 if pipe not in z.namelist():row['reason']='no_pipeline';audit.append(row);continue
 p=pd.read_csv(z.open(pipe));p=p[(p.pdb_id==id)&(p.pdb_chain=='A')].copy();p['pos']=p.res-offset;p=p.rename(columns={'mut_from':'pre','mut_to':'post','ddg':'FoldX'})
 keys=['pos','pre','post']; p=p[~p.duplicated(keys,False)]
 q=q[np.isfinite(q.fig3_y)].merge(p[keys+['FoldX']],on=keys,validate='one_to_one');q=q[np.isfinite(q.FoldX)].copy();q['dutton_y']=q.y;q['y']=q.fig3_y
 row['matched_foldx']=len(q);row['reason']='mapped';audit.append(row)
 if len(q):records.append(q)
pd.DataFrame(audit).to_csv(O/'Figure3_FoldX_mapping_audit.csv',index=False)
if not records:raise SystemExit('No exact matches')
d=pd.concat(records);d.to_csv(O/'Figure3_FoldX_matched_unfiltered.csv.gz',index=False,compression={'method':'gzip','mtime':0})
d=d[d.groupby(['pdb_id','pos']).pos.transform('size')>=10].copy();n=d.groupby('pdb_id').pos.nunique();ids=[i for i,v in n.items() if v>=30 and v>=inv.loc[i,'length']*.5];d=d[d.pdb_id.isin(ids)]
d.to_csv(O/'Figure3_FoldX_paired_primary_variants.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print('FoldX paired',len(d),'constructs',len(ids),flush=True)
res=[]
for pred in ['FoldX','RaSP']:
 for id,v in d.groupby('pdb_id'):
  s=[]
  for pos,q in v.groupby('pos'):
   x=q[pred].values;y=q.y.values;g=q.Grantham.values
   a=st.spearmanr(x,y).statistic if np.ptp(x)>0 and np.ptp(y)>0 else np.nan;b=st.spearmanr(g,y).statistic if np.ptp(g)>0 and np.ptp(y)>0 else np.nan
   s.append([x.mean(),y.mean(),x.var(),y.var(),np.mean((x-x.mean())*(y-y.mean())),a,b,a-b])
  s=np.array(s);xx,yy=s[:,0],s[:,1];bc=np.mean((xx-xx.mean())*(yy-yy.mean()));cv=s[:,4].mean();den=np.sqrt((xx.var()+s[:,2].mean())*(yy.var()+s[:,3].mean()))
  r= (bc+cv)/den
  w=(1/v.groupby('pos').pos.transform('size')).values;w/=w.sum(); x=v[pred].values;y=v.y.values;xc=x-w@x;yc=y-w@y;assert abs(r-(w@(xc*yc))/np.sqrt((w@(xc*xc))*(w@(yc*yc))))<1e-10
  res.append(dict(predictor=pred,pdb_id=id,sites=len(s),variants=len(v),total=r,between_component=bc/den,within_component=cv/den,mean_site_rho=np.nanmean(s[:,5]),grantham_site_rho=np.nanmean(s[:,6]),paired_rho_delta=np.nanmean(s[:,7]),cluster=inv.loc[id,'cluster_0.6'],between_minus_within=(bc-cv)/den))
r=pd.DataFrame(res);r.to_csv(O/'Figure3_FoldX_paired_metrics.csv',index=False)
if len(r):
 cols=['total','between_component','within_component','mean_site_rho','grantham_site_rho','paired_rho_delta','between_minus_within'];out=[]
 for pred,v in r.groupby('predictor'):
  groups=[q for _,q in v.groupby('cluster')];sums=np.array([q[cols].sum().values for q in groups]);ns=np.array([q[cols].count().values for q in groups]); idx=rng.integers(len(groups),size=(5000,len(groups)));sim=sums[idx].sum(1)/ns[idx].sum(1)
  for j,m in enumerate(cols):out.append(dict(predictor=pred,n_constructs=len(v),n_clusters=len(groups),metric=m,point=v[m].mean(),lo=np.quantile(sim[:,j],.025),hi=np.quantile(sim[:,j],.975)))
 pd.DataFrame(out).to_csv(O/'Figure3_FoldX_paired_bootstrap.csv',index=False)
print('done',flush=True)
