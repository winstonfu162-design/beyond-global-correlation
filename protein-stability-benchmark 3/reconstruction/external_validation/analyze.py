from pathlib import Path
import pandas as pd, numpy as np, scipy, scipy.stats as st, hashlib, json, zipfile, subprocess, platform, itertools, sys
P=Path(__file__).resolve().parent; R=P/'raw';O=P/'results';O.mkdir(exist_ok=True); rng=np.random.default_rng(20261217)
def read(name):return pd.read_csv(R/f'paper__datasets__tsuboyama__{name}.csv')
keys=['pdb_id','pre','pos','post']
e=read('tsuboyama_ddg_experimental'); p=read('other_predictors_tsuboyama')
assert not e.duplicated(keys).any() and not p.duplicated(keys).any()
for n in ['proteinmpnn_tsuboyama','esmif_tsuboyama']:
 q=e.merge(read(n)[keys+['ddG_experimental','chain']],on=keys+['chain'],validate='one_to_one',suffixes=('','_copy'))
 assert len(q)==len(e) and np.array_equal(q.ddG_experimental,q.ddG_experimental_copy)
d=e.merge(p[keys+['RaSP']],on=keys,validate='one_to_one',how='outer',indicator=True); assert (d._merge=='both').all()
aas='ACDEFGHIKLMNPQRSTVWY'; aa3=dict(zip('ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),aas))
inv=[]; positions=[]
for (id,ch,file),v in d.groupby(['pdb_id','chain','relative_path']):
 residues={}
 for l in (R/'pdb'/file).read_text().splitlines():
  if l.startswith('ATOM') and l[12:16].strip()=='CA' and l[21]==ch:
   # No insertion codes or alternate conformer ambiguity allowed.
   if l[26]!=' ' or l[16] not in (' ','A'):continue
   pos=int(l[22:26]); aa=aa3.get(l[17:20]); b=float(l[60:66])
   if pos in residues:raise ValueError((id,ch,pos))
   if aa:residues[pos]=(aa,b)
 good=[residues.get(i,('',np.nan))[0]==w for i,w in zip(v.pos,v.pre)]
 for row,ok in zip(v.itertuples(),good): positions.append((row.Index,ok,residues.get(row.pos,('',np.nan))[1]))
 inv.append(dict(pdb_id=id,chain=ch,length=len(residues),sequence=''.join(residues[i][0] for i in sorted(residues)),n_source=len(v),n_wt_match=sum(good),confidence_min=min(x[1] for x in residues.values()),confidence_max=max(x[1] for x in residues.values())))
inv=pd.DataFrame(inv); assert len(inv)==164
z=pd.DataFrame(positions,columns=['index','wt_match','b_factor']).set_index('index');d=d.join(z)
d['y']=d.ddG_experimental;g=pd.read_csv(P/'Grantham_matrix.csv',index_col=0).stack()
d=d[d.wt_match & d.pre.isin(list(aas)) & d.post.isin(list(aas)) & (d.pre!=d.post)& np.isfinite(d[['y','RaSP']]).all(axis=1)].copy();d['Grantham']=[g.loc[w,t] for w,t in zip(d.pre,d.post)]
# Source comparison: domainome WT sequence reconstruct using full verified table 5 rows.
raw=next((P.parent/'comparative_position'/'raw').glob('*Table_5*'))
with zipfile.ZipFile(raw) as zz:
 with zz.open(zz.namelist()[0]) as f: a=pd.read_csv(f,sep='\t',usecols=['domain_ID','uniprot_ID_mutation','aa_seq'])
m=a.uniprot_ID_mutation.str.extract(r'^([^_]+)_([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$')
a[['acc','wt','pos','alt']]=m;a=a.dropna().copy()
a=a[a.wt!=a.alt].drop_duplicates('domain_ID')
def reverse(r):
 i=int(r.pos)-int(r.domain_ID.split('_')[-1]); return r.aa_seq[:i]+r.wt+r.aa_seq[i+1:] if 0<=i<len(r.aa_seq) and r.aa_seq[i]==r.alt else ''
ds=[(i,reverse(r)) for i,r in a.set_index('domain_ID',drop=False).iterrows()];ds=[(i,s) for i,s in ds if s]
subprocess.run(['g++','-O3',str(P/'edit.cpp'),'-o',str(P/'edit_distance')],check=True)
seq=inv.sequence.tolist(); pairs=list(itertools.combinations(range(len(seq)),2)); bs=[(seq[i],seq[j]) for i,j in pairs]; cross=[(x,s) for x in seq for _,s in ds]
q=subprocess.run([str(P/'edit_distance')],input=''.join(f'{x} {y}\n' for x,y in bs+cross),text=True,capture_output=True,check=True)
similarity=np.array([1-int(k)/max(len(x),len(y)) for k,(x,y) in zip(q.stdout.splitlines(),bs+cross)])
assert len(similarity)==len(bs)+len(cross)
for thresh in [0.4,0.6,1.0]:
 par=list(range(len(seq)))
 def find(x):
  while par[x]!=x: x=par[x]
  return x
 for (i,j),s in zip(pairs,similarity):
  if s>=thresh:par[find(i)]=find(j)
 inv[f'cluster_{thresh}']=[find(i) for i in range(len(seq))]
crosssim=similarity[len(bs):].reshape(len(seq),len(ds))
inv['max_domainome_edit_similarity']=crosssim.max(axis=1);inv['nearest_domainome']=[ds[i][0] for i in crosssim.argmax(axis=1)]
inv['domainome_exact_containment']=[any(x in y or y in x for _,y in ds) for x in seq]
inv.to_csv(O/'construct_inventory.csv',index=False);d=d.merge(inv[['pdb_id','length','cluster_0.4','cluster_0.6','cluster_1.0','max_domainome_edit_similarity','domainome_exact_containment']],on='pdb_id',validate='many_to_one')
d.to_csv(O/'verified_matched_variants.csv.gz',index=False,compression={'method':'gzip','mtime':0})
# Explicit per-position calculation, independent implementation of prior vectorized moment method.
def calc(v):
 s=[]
 for (id,pos),z in v.groupby(['pdb_id','pos']):
  x=z.RaSP.to_numpy();y=z.y.to_numpy();g=z.Grantham.to_numpy()
  def rho(a,b):return st.spearmanr(a,b).statistic if len(np.unique(a))>1 and len(np.unique(b))>1 else np.nan
  r=rho(x,y);gr=rho(g,y)
  s.append([id,pos,len(z),x.mean(),y.mean(),np.var(x),np.var(y),np.mean((x-x.mean())*(y-y.mean())),r,gr,r-gr])
 s=pd.DataFrame(s,columns=['pdb_id','pos','n','x','y','vx','vy','cov','rankrho','grantham_rho','rank_delta'])
 res=[];errors=[]
 for id,k in s.groupby('pdb_id'):
  bx=k.x.var(ddof=0);by=k.y.var(ddof=0);bc=np.mean((k.x-k.x.mean())*(k.y-k.y.mean()));vx=k.vx.mean();vy=k.vy.mean();cv=k['cov'].mean()
  def div(a,b):return a/b if b>1e-14 else np.nan
  den=np.sqrt((bx+vx)*(by+vy));total=div(bc+cv,den)
  z=v[v.pdb_id==id];w=1/z.groupby('pos').pos.transform('size').to_numpy();w/=w.sum();x=z.RaSP.to_numpy();y=z.y.to_numpy();xc=x-w@x;yc=y-w@y
  direct=(w@ (xc*yc))/np.sqrt((w@(xc*xc))*(w@(yc*yc)))
  errors.append(abs(total-direct))
  res.append(dict(pdb_id=id,sites=len(k),variants=k.n.sum(),total=total,between_component=div(bc,den),within_component=div(cv,den),between_r=div(bc,np.sqrt(bx*by)),within_r=div(cv,np.sqrt(vx*vy)),mean_site_rho=k.rankrho.mean(),grantham_site_rho=k.grantham_rho.mean(),paired_rho_delta=k.rank_delta.mean(),rank_sites=k.rankrho.notna().sum(),paired_rank_sites=k.rank_delta.notna().sum(),between_minus_within=div(bc-cv,den)))
 assert max(errors)<1e-10
 return s,pd.DataFrame(res),max(errors)
allres=[];coverage=[];errors={}
for label,v,n in [('primary',d,10),('min5',d,5),('min15',d,15),('no_met',d[~((d.pre=='M')|(d.post=='M'))],10),('confidence70',d[d.b_factor>=70],10),('no_domainome_similarity',d[(d.max_domainome_edit_similarity<.60)&~d.domainome_exact_containment],10)]:
 q=v[v.groupby(['pdb_id','pos']).pos.transform('size')>=n]
 ns=q.groupby('pdb_id').pos.nunique(); c=inv[['pdb_id','length']].copy();c['sites']=c.pdb_id.map(ns).fillna(0);c['eligible']=(c.sites>=30)&(c.sites>=c.length*.5);c['mode']=label;coverage.append(c);q=q[q.pdb_id.isin(c.loc[c.eligible,'pdb_id'])]
 if len(q)==0:continue
 s,r,err=calc(q);errors[label]=err;r['mode']=label; allres.append(r)
 if label=='primary':
  s.to_csv(O/'site_metrics.csv',index=False);q.to_csv(O/'primary_variants.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 print(label,len(q),len(r),flush=True)
r=pd.concat(allres).merge(inv,on='pdb_id');r.to_csv(O/'construct_metrics.csv',index=False);pd.concat(coverage).to_csv(O/'coverage.csv',index=False)
cols=['total','between_component','within_component','between_r','within_r','mean_site_rho','grantham_site_rho','paired_rho_delta','between_minus_within']
boot=[]
for mode,z in r.groupby('mode'):
 for cluster in ['cluster_0.6','cluster_0.4','cluster_1.0','pdb_id']:
  groups=[v for _,v in z.groupby(cluster)]; sums=np.array([v[cols].sum().values for v in groups]); counts=np.array([v[cols].count().values for v in groups]);idx=rng.integers(0,len(groups),size=(5000,len(groups))); out=sums[idx].sum(axis=1)/counts[idx].sum(axis=1)
  for j,col in enumerate(cols):
   boot.append(dict(mode=mode,cluster=cluster,n_clusters=len(groups),n_constructs=len(z),variants=z.variants.sum(),sites=z.sites.sum(),metric=col,point=z[col].mean(),lo=np.quantile(out[:,j],.025),hi=np.quantile(out[:,j],.975)))
pd.DataFrame(boot).to_csv(O/'bootstrap.csv',index=False)
audit={'experimental_rows':len(e),'exact_score_copy_matches':len(e),'merged_rows':len(d),'wt_mismatches':int((~z.wt_match).sum()) if 'wt_match' in z else int(sum(inv.n_source-inv.n_wt_match)),'domainome_constructs_compared':len(ds),'direct_weighted_max_error_by_mode':errors,'versions':{'python':platform.python_version(),'pandas':pd.__version__,'numpy':np.__version__,'scipy':scipy.__version__},'seed':20261217}
(O/'audit.json').write_text(json.dumps(audit,indent=2))
