from common import *
import scipy.stats as st
dom=pd.read_csv(OUT/'domainome_construct_sequences.csv');ext=pd.read_csv(ROOT/'external_validation/results/construct_inventory.csv')
pairs=[]
for _,a in dom.iterrows():
    for _,b in ext.iterrows():
        s,t=a.reconstructed_wt,b.sequence
        if s in t:
            off=-t.index(s); overlap=len(s); unique=t.count(s)==1
        elif t in s:
            off=s.index(t); overlap=len(t); unique=s.count(t)==1
        else:continue
        pairs.append(dict(domain_ID=a.domain_ID,pdb_id=b.pdb_id,offset=off,overlap=overlap,exact=s==t,unique=unique,dom_len=len(s),ext_len=len(t),family=a.domain_ID.split('_')[-2],ext_cluster=b['cluster_0.6']))
p=pd.DataFrame(pairs);p.to_csv(OUT/'matched_construct_candidates.csv',index=False);print(p.to_string(index=False),flush=True)
d=pd.read_csv(OUT/'domainome_corrected_variants.csv.gz');d['local']=d.position-d.domain_ID.str.split('_').str[-1].astype(int)+1
# exact or unique containment. Require 10 substitutions/site; 10 shared sites for descriptive comparison,
# preserve all mapping candidates. Exact matches separately, no inference from small cohorts.
r=[]
for dataset,file,ypred in [('Raw','Original_source_primary_variants.csv.gz','raw_y'),('Dutton','primary_variants.csv.gz','y'),('Figure3','Figure3_FoldX_paired_primary_variants.csv.gz','y')]:
    e=pd.read_csv(ROOT/'external_validation/results'/file)
    for _,a in p[p.unique].iterrows():
        x=d[d.domain_ID==a.domain_ID].copy();x['pos']=x.local-a.offset
        h=e[e.pdb_id==a.pdb_id].copy()
        q=x.merge(h,left_on=['pos','wt_aa','mut_aa'],right_on=['pos','pre','post'],suffixes=('_dom','_ext'),validate='one_to_one')
        if len(q)==0: continue
        q['pair']=a.domain_ID+'|'+a.pdb_id;q['dataset']=dataset;q['exact']=a.exact
        r.append(q)
m=pd.concat(r,ignore_index=True);m.to_csv(OUT/'cross_platform_matched_variants.csv.gz',index=False)
rows=[]
for (dataset,pair),q in m.groupby(['dataset','pair']):
    for pred in ['RaSP','FoldX']:
        if pred+'_ext' not in q or pred+'_dom' not in q:continue
        for col in ['y_dom','y_ext','raw_y']:
            if col not in q or (col=='raw_y' and dataset!='Raw') or (col=='y_ext' and dataset=='Raw'):continue
            if dataset=='Raw' and pred=='FoldX':continue
            qq=q[np.isfinite(q[[pred+'_dom',pred+'_ext',col]]).all(axis=1)].copy();qq=qq[qq.groupby('pos').pos.transform('size')>=10]
            if len(qq)==0:continue
            z=qq.rename(columns={'pos':'position','Grantham_dom':'Grantham',col:'y'}).copy();z['domain_ID']=pair
            # position column original absolute position exists, remove before rename
            z=z.loc[:,~z.columns.duplicated(keep='last' if False else 'first')]
            z['position']=qq.pos.values
            for source in ['dom','ext']:
                s=site_stats(z,pred+'_'+source);met=metrics(s)
                rows.append(dict(dataset=dataset,pair=pair,exact=q.exact.iloc[0],endpoint=col,predictor=pred,input=source,score_mae=(qq[pred+'_dom']-qq[pred+'_ext']).abs().mean(),score_equal=np.isclose(qq[pred+'_dom'],qq[pred+'_ext'],atol=1e-5,rtol=0).sum(),**met))
pd.DataFrame(rows).to_csv(OUT/'cross_platform_crossed_metrics.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False),flush=True)
