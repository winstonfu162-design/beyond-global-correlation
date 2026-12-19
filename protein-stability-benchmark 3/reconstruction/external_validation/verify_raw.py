from pathlib import Path
import pandas as pd,numpy as np,zipfile,json,scipy.stats as st
P=Path(__file__).resolve().parent; R=P/'raw';O=P/'results'
z=zipfile.ZipFile(R/'Processed_K50_dG_datasets.zip')
def member(s):return next(i for i in z.namelist() if i.endswith('/'+s) and not i.startswith('__MACOSX'))
inv=pd.read_csv(O/'construct_inventory.csv'); a=pd.read_csv(z.open(member('Single_DMS_list.csv')),usecols=['name','aa_seq','WT_cluster']);inv['name']=inv.pdb_id+'.pdb';inv=inv.merge(a,left_on=['name','sequence'],right_on=['name','aa_seq'],how='left',validate='one_to_one');inv.to_csv(O/'Source_construct_mapping.csv',index=False)
print('exact WT',inv.WT_cluster.notna().sum(),'of',len(inv),flush=True)
seq=dict(zip(inv.loc[inv.WT_cluster.notna(),'name'],inv.loc[inv.WT_cluster.notna(),'sequence']))
found=[]
for chunk in pd.read_csv(z.open(member('Tsuboyama2023_Dataset2_Dataset3_20230416.csv')),usecols=['WT_name','mut_type','aa_seq','ddG_ML','dG_ML','deltaG_95CI','WT_cluster'],chunksize=100000,low_memory=False):
 q=chunk[chunk.WT_name.isin(seq)].copy();m=q.mut_type.str.extract(r'^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$');q[['pre','pos','post']]=m;q=q.dropna(subset=['pos','ddG_ML']);q.pos=q.pos.astype(int);q=q[q.pre!=q.post]
 if len(q):found.append(q)
d=pd.concat(found,ignore_index=True);d['pdb_id']=d.WT_name.str.removesuffix('.pdb');keys=['pdb_id','pre','pos','post']
d['sequence_match']=[s==seq[n][:p-1]+a+seq[n][p:] and seq[n][p-1]==w if 0<p<=len(seq[n]) else False for s,n,p,w,a in zip(d.aa_seq,d.WT_name,d.pos,d.pre,d.post)]
print('original source rows',len(d),'duplicate rows',int(d.duplicated(keys,False).sum()),'sequence mismatches',int((~d.sequence_match).sum()),flush=True)
d.to_csv(O/'Raw_primary_source_single_mutations.csv.gz',index=False,compression={'method':'gzip','mtime':0})
d['ddG_ML']=pd.to_numeric(d.ddG_ML,errors='coerce');print('nonfinite source measurements',int((~np.isfinite(d.ddG_ML)).sum()),flush=True);d=d[d.sequence_match & ~d.duplicated(keys,False) & np.isfinite(d.ddG_ML)].copy();d['raw_y']=-d.ddG_ML
e=pd.read_csv(O/'verified_matched_variants.csv.gz');q=e.merge(d[keys+['raw_y','WT_cluster','deltaG_95CI']],on=keys,how='inner',validate='one_to_one');q['source_difference']=q.y-q.raw_y;q.to_csv(O/'Dutton_original_score_comparison.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print('matched',len(q),'equal',np.isclose(q.y,q.raw_y,atol=1e-5,rtol=0).sum(),'abs diff median',q.source_difference.abs().median(),'max',q.source_difference.abs().max(),flush=True)
# direct-source analysis, exact source mapping only
a=q[q.groupby(['pdb_id','pos']).pos.transform('size')>=10].copy();count=a.groupby('pdb_id').pos.nunique(); ids=[i for i,n in count.items() if n>=30 and n>=.5*inv.set_index('pdb_id').loc[i,'length']];a=a[a.pdb_id.isin(ids)]
a.to_csv(O/'Original_source_primary_variants.csv.gz',index=False,compression={'method':'gzip','mtime':0})
res=[]
for id,v in a.groupby('pdb_id'):
 for label,col in [('Dutton_matched','y'),('Tsuboyama_original','raw_y')]:
  s=[]
  for pos,h in v.groupby('pos'):
   x=h.RaSP.values;y=h[col].values;g=h.Grantham.values
   def rho(x,y):return st.spearmanr(x,y).statistic if np.ptp(x)>0 and np.ptp(y)>0 else np.nan
   r=rho(x,y); gr=rho(g,y); s.append([x.mean(),y.mean(),x.var(),y.var(),np.mean((x-x.mean())*(y-y.mean())),r,gr,r-gr])
  s=np.array(s); xx,yy=s[:,0],s[:,1];bc=np.mean((xx-xx.mean())*(yy-yy.mean()));cv=s[:,4].mean();den=np.sqrt((xx.var()+s[:,2].mean())*(yy.var()+s[:,3].mean()))
  w=(1/v.groupby('pos').pos.transform('size')).values;w/=w.sum();x=v.RaSP.values;y=v[col].values;xc=x-w@x;yc=y-w@y
  assert abs((bc+cv)/den-(w@(xc*yc))/np.sqrt((w@(xc*xc))*(w@(yc*yc))))<1e-10
  res.append(dict(pdb_id=id,mode=label,sites=len(s),variants=len(v),total=(bc+cv)/den,between_component=bc/den,within_component=cv/den,mean_site_rho=np.nanmean(s[:,5]),grantham_site_rho=np.nanmean(s[:,6]),paired_rho_delta=np.nanmean(s[:,7]),between_minus_within=(bc-cv)/den,WT_cluster=str(v.WT_cluster.iloc[0]),edit_cluster=v['cluster_0.6'].iloc[0]))
r=pd.DataFrame(res);r.to_csv(O/'Original_source_metrics.csv',index=False); print(r.groupby('mode')[['variants','sites','total','between_component','within_component','mean_site_rho','grantham_site_rho','paired_rho_delta']].agg({'variants':'sum','sites':'sum','total':'mean','between_component':'mean','within_component':'mean','mean_site_rho':'mean','grantham_site_rho':'mean','paired_rho_delta':'mean'}).to_string(),flush=True)
rng=np.random.default_rng(20261217);cols=['total','between_component','within_component','mean_site_rho','grantham_site_rho','paired_rho_delta','between_minus_within']; out=[]
for label,v in r.groupby('mode'):
 for cluster in ['WT_cluster','edit_cluster']:
  groups=[h for _,h in v.groupby(cluster)]; ss=np.array([h[cols].sum().values for h in groups]);nn=np.array([h[cols].count().values for h in groups]);idx=rng.integers(len(groups),size=(5000,len(groups)));sim=ss[idx].sum(1)/nn[idx].sum(1)
  for j,c in enumerate(cols):out.append(dict(mode=label,cluster=cluster,n_constructs=len(v),n_clusters=len(groups),metric=c,point=v[c].mean(),lo=np.quantile(sim[:,j],.025),hi=np.quantile(sim[:,j],.975)))
pd.DataFrame(out).to_csv(O/'Original_source_bootstrap.csv',index=False)
