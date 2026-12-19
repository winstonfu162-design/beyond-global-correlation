"""Compare regenerated presentation outputs to frozen references."""
from pathlib import Path
import argparse, hashlib
import pandas as pd
from PIL import Image, ImageChops
root = Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--tables",type=Path,default=root/".work"/"tables")
p.add_argument("--figure-dir",type=Path,default=root/".work"/"reconstruction"/"m6"/"submission")
a=p.parse_args()
for ref in sorted((root/"results/reference").glob("Table_*.csv")):
    actual=a.tables/ref.name
    x,y=pd.read_csv(actual),pd.read_csv(ref)
    pd.testing.assert_frame_equal(x,y,check_dtype=False,rtol=0,atol=1e-10)
    print("PASS",ref.name,len(x),"rows")
for ref in sorted((root/"figures").glob("Figure*.tif")):
    actual=a.figure_dir/ref.name
    h=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()
    if h(actual)==h(ref):
        print("PASS byte-identical",ref.name)
    else:
        with Image.open(actual) as x, Image.open(ref) as y:
            if x.mode==y.mode and x.size==y.size and all(ImageChops.difference(x,y).getextrema()[i]==(0,0) for i in range(len(x.getbands()))):
                print("PASS pixel-identical (metadata differs)",ref.name)
            else:
                raise AssertionError(f"Figure mismatch: {ref.name}; inspect renderer/font/versions")
