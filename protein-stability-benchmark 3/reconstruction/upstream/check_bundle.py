"""Check staged bundle bytes, before source acquisition or computations."""
from pathlib import Path
import csv,hashlib
R=Path(__file__).resolve().parent.parent
with (R/'BUNDLE_SHA256.tsv').open(newline='',encoding='utf-8') as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
for row in rows:
    p=R/row['path']
    assert p.is_file() and p.stat().st_size==int(row['bytes']),row['path']
    assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256'],row['path']
print(f'PASS: {len(rows)} staged file hashes')
