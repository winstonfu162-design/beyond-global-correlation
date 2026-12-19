"""Generate a candidate inventory and byte-level manifest from the approved file tree.
Run only from a reviewed clean staging directory, not after raw-source acquisition there.
"""
import csv,hashlib,re
from pathlib import Path
root=Path(__file__).resolve().parents[1]
inventory=root/"documentation/FILE_INVENTORY.tsv"
manifest=root/"RELEASE_SHA256.tsv"
rows=[]
for path in sorted(root.rglob("*")):
    rel=path.relative_to(root)
    if any(x in {".git",".work",".venv","venv","__pycache__"} for x in rel.parts):continue
    if path.is_symlink():raise ValueError(f"Unexpected symlink: {rel}")
    if not path.is_file() or path in [inventory,manifest]:continue
    if path.suffix.lower() in {".zip",".gz",".pdb",".cif",".pt",".pth",".pkl",".pem",".key",".part",".pyc"}:
        raise ValueError(f"Blocked source/working/credential file: {rel}")
    if re.search(r"(^|/)(?:\.env(?:\.|$)|id_rsa|id_ed25519)",rel.as_posix()):
        raise ValueError(f"Blocked credential file: {rel}")
    if "raw" in rel.parts and rel.as_posix()!="reconstruction/scientific_correction/raw/rasp_tree.json":
        raise ValueError(f"Unexpected raw data: {rel}")
    if path.suffix.lower() in {".md",".py",".csv",".tsv",".json",".cff",".txt",".sh",".cpp"}:
        txt=path.read_text(errors="replace")
        if re.search(r"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----|gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{30,}|AKIA[A-Z0-9]{16}|sk-[A-Za-z0-9]{32,}",txt):
            # Literal regex definitions in this manifest authoring script do not represent credentials.
            if rel.as_posix()!="scripts/make_release_manifest.py": raise ValueError(f"Possible credential: {rel}")
    sha=hashlib.sha256(path.read_bytes()).hexdigest()
    kind="documentation / release metadata"
    if rel.parts[0]=="figures":kind="original derived figure"
    elif rel.parts[0]=="results" or "expected" in rel.parts or path.name in {"Matched_eligibility_flow.csv","matched_construct_candidates.csv","Table1_cohort_metrics.csv"}:kind="aggregate derived reference"
    elif path.suffix in {".py",".cpp",".sh"}:kind="analysis or packaging code"
    elif path.name=="Grantham_matrix.csv":kind="factual comparator matrix; source attribution review required"
    elif path.name in {"source_manifest.tsv","rasp_tree.json"}:kind="source locator metadata"
    elif path.suffix==".pdf":kind="original supporting publication material"
    rows.append([rel.as_posix(),path.stat().st_size,sha,kind,"Public working copy. See LICENSE_SCOPE.md for applicable terms."])
with inventory.open("w",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["path","bytes","sha256","category","release_status"]);w.writerows(rows)
# Inventory is itself covered by the checksum list, but cannot include its own hash.
rows.append([inventory.relative_to(root).as_posix(),inventory.stat().st_size,hashlib.sha256(inventory.read_bytes()).hexdigest()])
with manifest.open("w",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["path","bytes","sha256"]);w.writerows([x[:3] for x in rows])
print(f"Inventory: {len(rows)-1} files; release manifest: {len(rows)} checksums (manifest excludes itself).")
