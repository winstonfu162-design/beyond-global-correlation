from common import *
import zipfile,json
P=ROOT/'external_validation';R=P/'raw';O=P/'results'
z=zipfile.ZipFile(R/'Processed_K50_dG_datasets.zip');member=next(i for i in z.namelist() if i.endswith('/Tsuboyama2023_Dataset2_Dataset3_20230416.csv') and not i.startswith('__MACOSX'))
inv=pd.read_csv(O/'Source_construct_mapping.csv');names=set(inv.name)
fields=pd.read_csv(z.open(member),nrows=0).columns.tolist();print(fields,flush=True)
cols=[c for c in fields if c not in ['dna_seq','aa_seq_full']]
chunks=[]
for q in pd.read_csv(z.open(member),usecols=cols,chunksize=100000,low_memory=False,dtype={'ddG_ML':str,'dG_ML':str},keep_default_na=False):
    q=q[q.WT_name.isin(names)]
    m=q.mut_type.str.extract(r'^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$')
    q=q.assign(pre=m[0],pos=m[1],post=m[2])
    q=q[q.pos.notna()|(q.mut_type=='wt')|q.mut_type.str.lower().isin(['wildtype','wt','wild type'])]
    chunks.append(q)
d=pd.concat(chunks,ignore_index=True); print('types',d.mut_type.value_counts().head(10),flush=True)
wt=d[d.pos.isna()].copy();wt.to_csv(OUT/'original_WT_rows.csv.gz',index=False)
d=d[d.pos.notna()&(d.pre!=d.post)].copy();d.pos=d.pos.astype(int);d['pdb_id']=d.WT_name.str.removesuffix('.pdb')
seq=dict(zip(inv.name,inv.sequence));d['sequence_match']=[s==seq[n][:p-1]+a+seq[n][p:] and seq[n][p-1]==w if 0<p<=len(seq[n]) else False for s,n,p,w,a in zip(d.aa_seq,d.WT_name,d.pos,d.pre,d.post)]
d=d[d.sequence_match];d['ddG_numeric']=pd.to_numeric(d.ddG_ML,errors='coerce');d['missing']=~np.isfinite(d.ddG_numeric)
print('records',len(d),'missing',d.missing.sum(),'tokens',d.loc[d.missing,'ddG_ML'].value_counts(dropna=False).to_dict(),flush=True)
d[d.missing].to_csv(OUT/'nonfinite_source_records.csv.gz',index=False)
for field in ['pre','post','WT_name','WT_cluster','Stabilizing_mut']:
    if field in d:
        g=d.groupby(field,dropna=False).missing.agg(['size','sum','mean']);g.to_csv(OUT/f'missing_by_{field}.csv')
checks=[]
for field in cols:
    if field.startswith(('deltaG','log10','fitting','dG_ML')):
        n=pd.to_numeric(d[field],errors='coerce')
        for missing,h in d.groupby('missing'):
            v=n.loc[h.index];checks.append({'field':field,'missing_ddG':missing,'n':len(v),'finite':np.isfinite(v).sum(),'median':v[np.isfinite(v)].median(),'q05':v[np.isfinite(v)].quantile(.05),'q95':v[np.isfinite(v)].quantile(.95),'top_raw_tokens':str(h.loc[~np.isfinite(v),field].value_counts().head(5).to_dict())})
pd.DataFrame(checks).to_csv(OUT/'missing_measurement_characteristics.csv',index=False)
keys=['pdb_id','pre','pos','post'];assert not d.duplicated(keys).any()
e=pd.read_csv(O/'verified_matched_variants.csv.gz');q=e.merge(d[keys+['missing','ddG_numeric','dG_ML','deltaG','WT_name']],on=keys,how='left',validate='one_to_one',indicator='source_merge')
q['source_status']=np.where(q.source_merge!='both','not_present',np.where(q.missing==True,'nonfinite','finite'))
q['raw_y']=-q.ddG_numeric;q['source_difference']=q.y-q.raw_y
q.to_csv(OUT/'source_adjudicated_matches.csv.gz',index=False)
print(q.groupby('source_status')[['y','RaSP','Grantham']].agg(['size','mean','median']).to_string(),flush=True)
q.groupby('source_status')[['y','RaSP','Grantham']].agg(['size','mean','median','std']).to_csv(OUT/'missing_comparison_dutton.csv')
# within identical finite-match cohort compare published outcomes and possible WT offsets
f=q[q.source_status=='finite'].copy();f['negative_dG_ML']=-pd.to_numeric(f.dG_ML,errors='coerce');f['negative_deltaG']=-pd.to_numeric(f.deltaG,errors='coerce')
for c in ['raw_y','negative_dG_ML','negative_deltaG']:
    f[c+'_offset']=f.y-f[c]
    f[c+'_offset_centered']=f[c+'_offset']-f.groupby('pdb_id')[c+'_offset'].transform('median')
f.groupby('pdb_id')[[c for c in f if 'offset' in c]].agg(['median','std','min','max']).to_csv(OUT/'source_offset_diagnostics.csv')
print('offset diagnostics',f[[c for c in f if 'offset' in c]].abs().median().to_dict(),flush=True)
f[['pdb_id','pre','pos','post','y','raw_y','negative_dG_ML','negative_deltaG']].to_csv(OUT/'source_representation_comparison.csv.gz',index=False)
q=q.rename(columns={'pdb_id':'domain_ID','pos':'position'})
r=[]
for label,x in [('Dutton_all',q),('Dutton_finite_source_only',q[q.source_status=='finite']),('Dutton_source_present',q[q.source_status!='not_present']),('Tsuboyama_finite',q[q.source_status=='finite'].assign(y=lambda t:t.raw_y))]:
    z,_=summarize(x,label,['RaSP']);r.append(z)
write_summary(pd.concat(r),'missingness_sensitivity')
