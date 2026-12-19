"""Presentation-only exports of Tables S1–S5; no estimator settings changed.
Run after upstream/rebuild.py and m6/build_figures.py. --analysis-root selects
a clean extraction of the original private frozen archives for offline testing.
"""
from pathlib import Path
import argparse
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--analysis-root", type=Path, default=ROOT/"reconstruction")
p.add_argument("--out", type=Path, default=ROOT/"results"/"generated")
a = p.parse_args()
r = a.analysis_root.resolve()
out = a.out.resolve()
out.mkdir(parents=True, exist_ok=True)
c = r/"scientific_correction/results"
e = r/"external_validation/results"
d = r/"director_C1"
keys = ["dataset", "predictor", "input"]
s = pd.read_csv(d/"common_site_sensitivity.csv")
b = pd.read_csv(d/"independent_bootstrap.csv").query("cluster == 'family'")
s1 = s.query("min_substitutions == 10").merge(b[keys+["lo","hi"]],on=keys,validate="one_to_one")
# Expand internal codes only for presentation.
labels = {'dom': 'abundance-source scores', 'ext': 'folding-source scores'}
for frame in (s1, s):
    if not frame['input'].isin(labels).all():
        raise ValueError('Unexpected score source')
    frame['input'] = frame['input'].map(labels)
s1[keys+["pairs","sites","abundance","folding","difference","lo","hi"]].to_csv(out/"Table_S1.csv",index=False)
s.query("min_substitutions == 19")[keys+["pairs","families","sites","variants","abundance","folding","difference"]].to_csv(out/"Table_S2.csv",index=False)
cols = ["label","predictor","constructs","sites","variants","delta"]
pd.concat([pd.read_csv(c/f)[cols] for f in ["duplicate_sensitivity_summary.csv","duplicate_RaSP_only_summary.csv","missingness_sensitivity_summary.csv"]],ignore_index=True).to_csv(out/"Table_S3.csv",index=False)

# Counts only, not variant-level exports. Reconstruct S5 rather than copying the archived flow.
roster = pd.read_csv(c/"matched_construct_candidates.csv")
roster["pair"] = roster.domain_ID+"|"+roster.pdb_id
ab = pd.read_csv(c/"domainome_corrected_variants.csv.gz",usecols=["domain_ID"]).domain_ID.value_counts()
joined = pd.read_csv(c/"cross_platform_matched_variants.csv.gz",usecols=["dataset","pair","pos"])
sites = pd.read_csv(d/"independent_site_metrics.csv.gz")
summary = []
for ds, file in [("Raw","Original_source_primary_variants.csv.gz"),("Dutton","primary_variants.csv.gz"),("Figure3","Figure3_FoldX_paired_primary_variants.csv.gz")]:
    f = pd.read_csv(e/file,usecols=["pdb_id"]).pdb_id.value_counts()
    j = joined[joined.dataset==ds].groupby("pair").size()
    ep = "raw_y" if ds=="Raw" else "y_ext"
    # Identical informative sites on both endpoints for RaSP, fixed abundance-source input.
    z = sites.query("dataset == @ds and pred == 'RaSP' and inp == 'dom'")
    z = z.pivot(index=["pair","pos","n"],columns="endpoint",values="delta").reset_index().dropna(subset=["y_dom",ep])
    z = z[z.n>=10]
    n = z.groupby("pair").size()
    z = z[z.pair.isin(n[n>=10].index)]
    n = z.groupby("pair").size()
    v = z.groupby("pair").n.sum()
    for suffix, series, index in [
        ("abundance_primary_rows",ab,roster.domain_ID),
        ("folding_primary_rows",f,roster.pdb_id),
        ("joined_rows",j,roster.pair),
        ("retained_sites",n,roster.pair),
        ("retained_rows",v,roster.pair)]:
        roster[ds+"_"+suffix] = index.map(series).fillna(0).astype(int)
    summary.append(dict(representation=ds,candidate_pairs=len(roster),joined_pairs=int((roster[ds+"_joined_rows"]>0).sum()),joined_rows=int(j.sum()),eligible_pairs=len(n),retained_sites=int(n.sum()),retained_rows=int(v.sum())))
roster.to_csv(out/"Table_S5.csv",index=False)
pd.DataFrame(summary).to_csv(out/"Table_S4.csv",index=False)
# Compare all 416 CSV data cells (including the derived pair key) to frozen source.
ref = pd.read_csv(ROOT/"reconstruction/Matched_eligibility_flow.csv")
pd.testing.assert_frame_equal(roster,ref,check_dtype=False)
print(f"PASS S5: {roster.shape[0]} rows x {roster.shape[1]} columns, exact archived match")
table = r/"m6/support/Table1_cohort_metrics.csv"
if table.is_file():
    pd.read_csv(table).to_csv(out/"Table_1.csv",index=False)
else:
    print("Table 1 not exported: run m6/build_figures.py first.")
print("Exported supplementary tables S1–S5:",out)
