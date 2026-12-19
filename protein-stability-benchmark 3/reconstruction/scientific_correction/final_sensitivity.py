from common import *
x=pd.read_csv(OUT/'RaSP_training_overlap.csv');print(x.groupby('dataset').agg(n=('construct','size'),cavity=('cavity_exact_ID','sum'),downstream=('downstream_exact_ID','sum')).to_string())
x['sequence_flag']=(x.identity>=.5)&(x.query_coverage>=.8)
print(x.groupby('dataset').sequence_flag.sum().to_string()); print(x[x.cavity_exact_ID].to_string(index=False))
r=[]
for dataset,path in [('Domainome',OUT/'domainome_corrected_variants.csv.gz'),('Tsuboyama',ROOT/'external_validation/results/Original_source_primary_variants.csv.gz')]:
    d=pd.read_csv(path)
    if dataset=='Tsuboyama':d=d.rename(columns={'pdb_id':'domain_ID','pos':'position'}).assign(y=lambda q:q.raw_y)
    ids=x[(x.dataset==dataset)&(x.sequence_flag|x.cavity_exact_ID|x.downstream_exact_ID)].construct
    for label,z in [('all',d),('exclude_flagged',d[~d.domain_ID.isin(ids)])]:
        a,_=summarize(z,dataset+'_'+label,['RaSP']);r.append(a)
write_summary(pd.concat(r),'RaSP_overlap_sensitivity')
# Original vs published figure source values on exact constructs and substitution keys.
keys=['pdb_id','pre','pos','post']
a=pd.read_csv(OUT/'source_adjudicated_matches.csv.gz')
b=pd.read_csv(ROOT/'external_validation/results/Figure3_FoldX_matched_unfiltered.csv.gz')
print('figure3 columns',b.columns.tolist(),flush=True)
b=b[keys+['fig3_y']].drop_duplicates();assert not b.duplicated(keys).any()
q=a.merge(b,on=keys,how='outer',indicator='figure3_match',validate='one_to_one')
q['Dutton_minus_figure3']=q.y-q.fig3_y;q['raw_minus_figure3']=q.raw_y-q.fig3_y
q[keys+['y','raw_y','fig3_y','source_status','figure3_match','Dutton_minus_figure3','raw_minus_figure3']].to_csv(OUT/'three_source_representation.csv.gz',index=False)
print(q[['Dutton_minus_figure3','raw_minus_figure3']].abs().agg(['count','median','max']).to_string(),flush=True)
print('within 1e-5',q[['Dutton_minus_figure3','raw_minus_figure3']].abs().le(1e-5).sum().to_dict(),flush=True)
