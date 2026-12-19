from common import *
import scipy.stats as st
rng=np.random.default_rng(SEED)
r=pd.read_csv(OUT/'cross_platform_crossed_metrics.csv');r=r[r.sites>=10]
pairs=pd.read_csv(OUT/'matched_construct_candidates.csv');pairs['pair']=pairs.domain_ID+'|'+pairs.pdb_id
v=r.merge(pairs[['pair','family','ext_cluster']],on='pair',validate='many_to_one')
s=[]
for (ds,pred,inp),h in v.groupby(['dataset','predictor','input']):
    h=h.pivot(index=['pair','family','ext_cluster'],columns='endpoint',values='paired_rho_delta').reset_index()
    ep='raw_y' if ds=='Raw' else 'y_ext';h['change']=h[ep]-h.y_dom
    for cluster in ['family','ext_cluster']:
        g=h.groupby(cluster).change.agg(['sum','count']);idx=rng.integers(len(g),size=(5000,len(g)));sim=g['sum'].values[idx].sum(1)/g['count'].values[idx].sum(1)
        s.append(dict(dataset=ds,predictor=pred,input=inp,cluster=cluster,pairs=len(h),clusters=len(g),abundance=h.y_dom.mean(),folding=h[ep].mean(),difference=h.change.mean(),lo=np.quantile(sim,.025),hi=np.quantile(sim,.975)))
pd.DataFrame(s).to_csv(OUT/'cross_platform_cluster_bootstrap.csv',index=False);print(pd.DataFrame(s).to_string(index=False),flush=True)
# Complete 19-alt coverage: exact same substitution composition conditional on wild-type;
# report separately equal-wild-type averages; no outcome-dependent filtering.
d=pd.read_csv(OUT/'domainome_corrected_variants.csv.gz')
e=pd.read_csv(ROOT/'external_validation/results/Figure3_FoldX_paired_primary_variants.csv.gz').drop(columns=['wt_aa'],errors='ignore').rename(columns={'pdb_id':'domain_ID','pos':'position','pre':'wt_aa','post':'mut_aa'})
res=[]
for label,x in [('Domainome',d),('Figure3',e)]:
    x=x[x.groupby(['domain_ID','position']).position.transform('size')==19].copy()
    for pred in ['RaSP','FoldX']:
        q=site_stats(x,pred).merge(x[['domain_ID','position','wt_aa']].drop_duplicates(),on=['domain_ID','position'])
        g=q.groupby(['domain_ID','wt_aa']).rank_delta.mean().reset_index().groupby('wt_aa').rank_delta.agg(['mean','count']).reset_index()
        g['label']=label;g['predictor']=pred;res.append(g)
pd.concat(res).to_csv(OUT/'complete_19_substitution_WT_strata.csv',index=False)
# Outcome per-site spread in dimensionless within-construct robust scale; sensitivity to range
# not causal adjustment. Do not compare raw scales in incompatible units.
allr=[]
for label,x in [('Domainome',d),('Figure3',e)]:
    q=x.copy()
    scale=q.groupby('domain_ID').y.transform(lambda x:x.quantile(.95)-x.quantile(.05));q=q[scale>0].copy();q['y_scaled']=q.y/scale[scale>0]
    group=q.groupby(['domain_ID','position']);spread=group.y_scaled.std(ddof=0);spread=spread.rename('spread').reset_index()
    for pred in ['RaSP','FoldX']:
        a=site_stats(q,pred).merge(spread,on=['domain_ID','position'])
        a['range_bin']=pd.cut(a.spread,[-1,.05,.1,.2,.3,.5,np.inf]);a['label']=label;a['predictor']=pred
        allr.append(a)
v=pd.concat(allr);g=v.groupby(['label','predictor','range_bin','domain_ID'],observed=True).rank_delta.mean().reset_index();g.groupby(['label','predictor','range_bin'],observed=True).rank_delta.agg(['mean','count']).to_csv(OUT/'normalized_within_site_range_sensitivity.csv')
