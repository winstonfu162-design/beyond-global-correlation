from common import *
import json, concurrent.futures,urllib.request
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
j=json.load(open(ROOT/'scientific_correction/raw/rasp_tree.json'));sha=j['sha'];raw=ROOT/'scientific_correction/raw';dest=raw/'training_pdb';dest.mkdir(exist_ok=True)
paths=[x['path'] for x in j['tree'] if x['path'].startswith('data/train/downstream/structure/raw/') and x['path'].endswith('.pdb')]
def get(path):
    target=dest/Path(path).name
    try:
        if not target.exists():urllib.request.urlretrieve(f'https://raw.githubusercontent.com/david-a-parry/RaSP/{sha}/{path}',target)
        return path,target,None
    except Exception as e:return path,target,str(e)
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as pool:
    downloads=list(pool.map(get,paths))
pd.DataFrame(downloads,columns=['path','local','failure']).assign(local=lambda x:x.local.map(lambda y:Path(y).name)).to_csv(OUT/'RaSP_training_downloads.csv',index=False)
parser=PDBParser(QUIET=True);targets=[]
for _,f,err in downloads:
    if err:continue
    for c in parser.get_structure(f.stem,f)[0]:
        seq=''.join(seq1(r.resname,undef_code='X') for r in c if r.id[0]==' ' and 'CA' in r)
        if len(seq)>=20:targets.append((f.stem,c.id,seq))
pd.DataFrame(targets,columns=['pdb','chain','sequence']).to_csv(OUT/'RaSP_downstream_training_sequences.csv',index=False)
cavity=set((raw/'pdbids.txt').read_text().upper().split());down=set(pd.read_csv(raw/'ddg.csv').pdbid.str.upper())
# Global edit similarity is conservative for fragments; local Smith-Waterman with match/mismatch/gap,
# report identity and query coverage, not definitive homology. All chains >=20.
a=PairwiseAligner();a.mode='local';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-3;a.extend_gap_score=-.5
inv=pd.read_csv(ROOT/'external_validation/results/construct_inventory.csv');dom=pd.read_csv(OUT/'domainome_construct_sequences.csv')
queries=[('Tsuboyama',x.pdb_id,x.sequence) for _,x in inv.iterrows()]+[('Domainome',x.domain_ID,x.reconstructed_wt) for _,x in dom.iterrows()]
rows=[]
for dataset,i,s in queries:
    best=None
    for pdb,ch,t in targets:
        score=a.score(s,t)
        if best is None or score>best[0]:best=(score,pdb,ch,t)
    score,pdb,ch,t=best;al=a.align(s,t)[0];counts=al.counts()
    aligned=sum(b-a0 for a0,b in al.aligned[0]);rows.append(dict(dataset=dataset,construct=i,cavity_exact_ID=i.upper() in cavity,downstream_exact_ID=i.upper() in down,nearest_training_pdb=pdb,chain=ch,alignment_score=score,identity=counts.identities/(counts.identities+counts.mismatches+counts.gaps),query_coverage=aligned/len(s)))
pd.DataFrame(rows).to_csv(OUT/'RaSP_training_overlap.csv',index=False)
print('training structures',len(paths),'downloaded',sum(x[2] is None for x in downloads),'chains',len(targets),'cavity IDs',len(cavity),'downstream IDs',len(down),flush=True)
