"""Check bytes of all listed release files."""
from pathlib import Path
import hashlib,csv
root=Path(__file__).resolve().parents[1]
with (root/"RELEASE_SHA256.tsv").open(newline="") as f:
    rows=list(csv.DictReader(f,delimiter="\t"))
for row in rows:
    path=root/row["path"]
    if not path.is_file() or path.stat().st_size!=int(row["bytes"]) or hashlib.sha256(path.read_bytes()).hexdigest()!=row["sha256"]:
        raise RuntimeError("Missing or changed: "+row["path"])
print(f"PASS {len(rows)} release file hashes")
