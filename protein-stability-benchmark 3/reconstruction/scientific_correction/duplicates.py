from common import *
import zipfile,json
P=ROOT/'comparative_position'
def read(n,cols=None):
    z=zipfile.ZipFile(next((P/'raw').glob(f'*Table_{n}*')))
    return pd.read_csv(z.open(z.namelist()[0]),sep='\t',usecols=cols,low_memory=False)
a=read(5);m=a.uniprot_ID_mutation.str.extract(r'^([^_]+)_([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$')
a[['accession','wt_aa','position','mut_aa']]=m;a.position=pd.to_numeric(a.position)
a=a[(a.accession==a.uniprot_ID)&(a.wt_aa!=a.mut_aa)].copy()
keys=['domain_ID','uniprot_ID','position','wt_aa','mut_aa']
du=a[a.duplicated(keys,False)].copy();du.to_csv(OUT/'duplicate_source_rows.csv.gz',index=False)
g=du.groupby(keys,dropna=False);n=g.size().rename('rows');counts=g.nunique(dropna=True);full=g.nunique(dropna=False)
audit=pd.DataFrame({'rows':n})
for col in counts:
    audit[col+'_unique_nonmissing']=counts[col]
    audit[col+'_unique_including_missing']=full[col]
audit.reset_index().to_csv(OUT/'duplicate_key_audit.csv.gz',index=False)
field=pd.DataFrame({'conflicting_nonmissing_groups':(counts>1).sum(),'differing_including_missing_groups':(full>1).sum(),'all_missing_groups':(counts==0).sum()})
field.to_csv(OUT/'duplicate_field_audit.csv')
print('rows',len(du),'groups',len(n),'domains',du.domain_ID.nunique(),'size dist',n.value_counts().to_dict(), 'exact duplicate extra rows',len(du)-len(du.drop_duplicates()),flush=True);print(field.to_string(),flush=True)
b=read(2,keys+['aa_seq','normalized_fitness','normalized_fitness_sigma']);assert not b.dropna(subset=keys).duplicated(keys).any()
d=a.merge(b,on=keys,how='inner',validate='many_to_one',suffixes=('','_t2'))
d=d[(d.aa_seq==d.aa_seq_t2)&((d.scaled_fitness-d.normalized_fitness).abs()<=1e-5)].copy()
d['original_duplicate']=pd.MultiIndex.from_frame(d[keys]).isin(n.index)
d['length']=d.aa_seq.str.len()
start=d.domain_ID.str.split('_').str[-1].astype(int)
wt=[s[:int(p)-j]+w+s[int(p)-j+1:] if 0<=int(p)-j<len(s) and s[int(p)-j]==t else '' for s,p,j,w,t in zip(d.aa_seq,d.position,start,d.wt_aa,d.mut_aa)]
d['reconstructed_wt']=wt;d=d[d.reconstructed_wt!=''];conf=d.groupby('domain_ID').reconstructed_wt.nunique();d=d[~d.domain_ID.isin(conf[conf>1].index)]
d[['domain_ID','uniprot_ID','reconstructed_wt','length']].drop_duplicates().to_csv(OUT/'domainome_construct_sequences.csv',index=False)
d['y']=-d.scaled_fitness;d['sigma']=d.scaled_fitness_sigma
gmat=pd.read_csv(P/'Grantham_matrix.csv',index_col=0).stack();d['Grantham']=[gmat.loc[(w,t)] for w,t in zip(d.wt_aa,d.mut_aa)]
cols=['y','sigma','RaSP','FoldX','Grantham','rsasa','length']
single=d[~d.original_duplicate][keys+cols].copy();dup=d[d.original_duplicate].copy();group=dup.groupby(keys)
unique=group[cols].nunique();med=group[cols].median().reset_index()
# consensus: at most one nonmissing value per selected field; no arbitrary conflicting input.
good=unique[['y','sigma','RaSP','FoldX','Grantham','length']].le(1).all(axis=1)
cons=med[pd.MultiIndex.from_frame(med[keys]).isin(good[good].index)]
# exact dedup on selected measurements and predictors; drop any remaining conflicting key
ex=dup[keys+cols].drop_duplicates();ex=ex[~ex.duplicated(keys,False)]
report={'source_rows':len(du),'groups':len(n),'sizes':n.value_counts().to_dict(),'selected_valid_rows':len(dup),'selected_valid_groups':len(unique),'consensus_groups':len(cons),'exact_selected_groups':len(ex),'median_groups':len(med)}
print(report,flush=True);(OUT/'duplicate_counts.json').write_text(json.dumps(report,indent=2))
r=[]
for label,x in [('original_exclusion',single),('selected_exact_dedup',pd.concat([single,ex])),('consensus',pd.concat([single,cons])),('median_diagnostic',pd.concat([single,med]))]:
    z,selected=summarize(x,label,['RaSP','FoldX']);r.append(z)
    if label=='consensus':selected.to_csv(OUT/'domainome_corrected_variants.csv.gz',index=False,compression={'method':'gzip','mtime':0})
write_summary(pd.concat(r),'duplicate_sensitivity')
# Predictor-specific adjudication: identical abundance and RaSP values justify collapsing even if FoldX conflicts.
good_r=unique[['y','sigma','RaSP','Grantham','length']].le(1).all(axis=1)
cr=med[pd.MultiIndex.from_frame(med[keys]).isin(good_r[good_r].index)].copy()
cr['FoldX']=np.nan
all_r=pd.concat([single,cr])
r=[]
for label,x in [('RaSP_original',single),('RaSP_consensus_recovered',all_r)]:
    z,selected=summarize(x,label,['RaSP']);r.append(z)
    if label.endswith('recovered'):selected.to_csv(OUT/'domainome_RaSP_consensus_variants.csv.gz',index=False,compression={'method':'gzip','mtime':0})
write_summary(pd.concat(r),'duplicate_RaSP_only')
# Preserve all eligible source rows in containment candidates even when primary criteria exclude construct.
candidate=pd.read_csv(OUT/'matched_construct_candidates.csv')
all_r[all_r.domain_ID.isin(candidate.domain_ID)].to_csv(OUT/'containment_domainome_unfiltered.csv.gz',index=False)
