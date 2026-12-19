"""Independent replay of the archived primary cluster-bootstrap draws.
Uses already-eligible variant rows for abundance; original folding and Figure3
construct metric tables are produced by the upstream reconstruction.
Original draw order, seeds, group definitions and percentile rule preserved.
"""
from pathlib import Path
import argparse, sys
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--analysis-root",type=Path,default=root/".work/reconstruction")
a=p.parse_args()
r=a.analysis_root.resolve()
sys.path.insert(0,str(r/"scientific_correction"))
from common import site_stats, metrics
c=r/"scientific_correction/results"
e=r/"external_validation/results"
d=pd.read_csv(c/"domainome_corrected_variants.csv.gz")
meta=d[["domain_ID","uniprot_ID"]].drop_duplicates().rename(columns={"uniprot_ID":"uniprot"})
meta["family"]=meta.domain_ID.str.split("_").str[-2]
cols=["total","between_component","within_component","between_r","within_r","observed_position_variance","predicted_position_variance","mean_site_rho","grantham_site_rho","paired_rho_delta","between_minus_within"]
rng=np.random.default_rng(20261216)
out=[]
for pred in ["FoldX","RaSP"]:
    sites=site_stats(d,pred)
    v=pd.DataFrame([dict(domain_ID=k,**metrics(h)) for k,h in sites.groupby("domain_ID")]).merge(meta,on="domain_ID",validate="one_to_one")
    v["between_minus_within"]=v.between_component-v.within_component
    for k in cols:
        for cluster in ["family","uniprot"]:
            ag=v.groupby(cluster)[k].agg(["sum","count"])
            idx=rng.integers(len(ag),size=(5000,len(ag)))
            sim=ag["sum"].to_numpy()[idx].sum(axis=1)/ag["count"].to_numpy()[idx].sum(axis=1)
            lo,hi=np.quantile(sim,[.025,.975])
            out.append(dict(predictor=pred,metric=k,cluster=cluster,n_clusters=len(ag),estimate=v[k].mean(),lo=lo,hi=hi))
def check(rows,ref):
    old=pd.read_csv(root/"results/reference/bootstrap"/ref.name); pd.testing.assert_frame_equal(pd.read_csv(ref),old,check_dtype=False,atol=1e-10,rtol=0)
    pd.testing.assert_frame_equal(pd.DataFrame(rows),old,check_dtype=False,atol=1e-10,rtol=0)
    print("PASS",ref.name,len(old),"rows")
check(out,r/"comparative_position/results/cluster_bootstrap.csv")
cols=["total","between_component","within_component","mean_site_rho","grantham_site_rho","paired_rho_delta","between_minus_within"]
rng=np.random.default_rng(20261217)
out=[]
for label,v in pd.read_csv(e/"Original_source_metrics.csv",dtype={"WT_cluster":str}).groupby("mode"):
    for cluster in ["WT_cluster","edit_cluster"]:
        groups=[h for _,h in v.groupby(cluster)]
        ss=np.array([h[cols].sum().values for h in groups])
        nn=np.array([h[cols].count().values for h in groups])
        idx=rng.integers(len(groups),size=(5000,len(groups)))
        sim=ss[idx].sum(1)/nn[idx].sum(1)
        for j,k in enumerate(cols):
            out.append(dict(mode=label,cluster=cluster,n_constructs=len(v),n_clusters=len(groups),metric=k,point=v[k].mean(),lo=np.quantile(sim[:,j],.025),hi=np.quantile(sim[:,j],.975)))
check(out,e/"Original_source_bootstrap.csv")
rng=np.random.default_rng(20261217)
out=[]
for pred,v in pd.read_csv(e/"Figure3_FoldX_paired_metrics.csv").groupby("predictor"):
    groups=[q for _,q in v.groupby("cluster")]
    ss=np.array([q[cols].sum().values for q in groups])
    nn=np.array([q[cols].count().values for q in groups])
    idx=rng.integers(len(groups),size=(5000,len(groups)))
    sim=ss[idx].sum(1)/nn[idx].sum(1)
    for j,k in enumerate(cols):
        out.append(dict(predictor=pred,n_constructs=len(v),n_clusters=len(groups),metric=k,point=v[k].mean(),lo=np.quantile(sim[:,j],.025),hi=np.quantile(sim[:,j],.975)))
check(out,e/"Figure3_FoldX_paired_bootstrap.csv")
