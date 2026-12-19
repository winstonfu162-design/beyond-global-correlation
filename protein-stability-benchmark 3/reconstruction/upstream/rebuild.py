"""M6 upstream reconstruction v1.0; run from a fresh combined extraction, never the freeze."""
from pathlib import Path
import argparse,csv,hashlib,os,shutil,subprocess,sys,urllib.request
R=Path(__file__).resolve().parent.parent
p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,help='Optional directory containing raw inputs at the manifest-relative paths');p.add_argument('--acquire-only',action='store_true');p.add_argument('--verify-only',action='store_true');p.add_argument('--core-only',action='store_true',help='Skip the optional training-overlap audit and its dependent sensitivity');a=p.parse_args()
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def valid(p,row):return p.is_file() and p.stat().st_size==int(row['bytes']) and digest(p)==row['sha256']
with (R/'upstream/source_manifest.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
for row in rows:
 dst=R/row['path'];dst.parent.mkdir(parents=True,exist_ok=True)
 if not valid(dst,row):
  if a.verify_only:raise RuntimeError('Missing or invalid: '+row['path'])
  tmp=dst.with_name(dst.name+'.part')
  if a.cache and valid(a.cache/row['path'],row):shutil.copyfile(a.cache/row['path'],tmp)
  else:
   with urllib.request.urlopen(row['url'],timeout=180) as src,tmp.open('wb') as out:shutil.copyfileobj(src,out,1024*1024)
  if not valid(tmp,row):raise RuntimeError('Hash mismatch: '+row['path'])
  tmp.replace(dst)
print('Verified all',len(rows),'raw inputs',flush=True)
if a.acquire_only or a.verify_only:sys.exit()
env=dict(os.environ,OPENBLAS_NUM_THREADS='1')
for path in ['scientific_correction/results','m6/submission','m6/support']:(R/path).mkdir(parents=True,exist_ok=True)
# The archived candidate table is a seed solely for the auxiliary containment export in duplicates.py.
# The matching stage reconstructs the candidate table from sequences and must reproduce it.
seed=(R/'scientific_correction/results/matched_construct_candidates.csv').read_bytes()
for s in ['comparative_position/analyze.py','external_validation/analyze.py','external_validation/verify_raw.py','external_validation/foldx_figure3.py','scientific_correction/duplicates.py','scientific_correction/missing.py','scientific_correction/matched.py','scientific_correction/sensitivity.py','scientific_correction/provenance.py','scientific_correction/final_sensitivity.py','director_C1/verify_independent.py','director_C1/bootstrap_independent.py','m4/replay.py']:
 if a.core_only and s in ['scientific_correction/provenance.py','scientific_correction/final_sensitivity.py']:
  print('SKIP optional:',s,flush=True);continue
 print('RUN',s,flush=True);subprocess.run([sys.executable,str(R/s)],check=True,cwd=R,env=env)
 if s.endswith('/matched.py'):
  import pandas as pd,io
  old=pd.read_csv(io.BytesIO(seed));new=pd.read_csv(R/'scientific_correction/results/matched_construct_candidates.csv')
  pd.testing.assert_frame_equal(old,new)
subprocess.run([sys.executable,str(R/'upstream/verify_summaries.py')]+(['--core-only'] if a.core_only else []),check=True,cwd=R,env=env)
print('Rebuild completed; compare regenerated tables against frozen manifests/archived outputs; byte-identical gzip is not required.')
