"""Fetch the public Vesuvius Challenge skeletons for noncommercial research."""
import re, argparse, hashlib
from urllib.request import urlopen, Request
from pathlib import Path
BASE="https://dl.ash2txt.org/datasets/fiber-skeletons/Dataset004_sk-fibers-binary-20250728/nml/"
RX=r"fibers_(?:s1a|s3|s5)_\d{5}z_\d{5}y_\d{5}x_(?:256|512)_v\d{2}\.nml"
def get(name,limit):
    if name: assert re.fullmatch(RX,name)
    with urlopen(Request(BASE+name,headers={"User-Agent":"Sutures-fiber-experiment/0.1"}),timeout=65)as r:
        if r.status!=200 or r.geturl()!=BASE+name:raise ValueError("Unexpected response")
        data=r.read(limit+1)
    if len(data)>limit:raise ValueError("Larger than expected")
    return data
def digest(data):return hashlib.sha256(data).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("group",choices=["s1a","s3","s5"])
    ap.add_argument("--out",type=Path,default=Path("nml"))
    ap.add_argument("--manifest",type=Path,default=Path("skeletons.sha256"))
    args=ap.parse_args()
    ref={}
    if args.manifest.exists():
        for line in args.manifest.read_text().splitlines():
            sha,path=line.split()
            if not re.fullmatch(RX,path):raise ValueError("Unsafe filename")
            ref[path]=sha
        files=sorted(ref)
    else:
        files=sorted(set(re.findall('href="('+RX+')"',get('',150000).decode())))
    grp=[s for s in files if s.startswith('fibers_'+args.group+'_')]
    if len(grp)!={'s1a':8,'s3':8,'s5':15}[args.group]:raise ValueError("Unexpected file count")
    args.out.mkdir(exist_ok=True,parents=True)
    for f in grp:
        p=args.out/f
        data=p.read_bytes() if p.exists() else get(f,16*1024*1024)
        if b'<things' not in data[:2048] or b'</things>' not in data[-4096:]:raise ValueError(f)
        sig=digest(data)
        if ref and ref[f]!=sig:raise ValueError(f"Check data release for {f}")
        if not p.exists():
            with p.open('xb')as dst:dst.write(data)
        print(sig,f,flush=True)
if __name__=='__main__':main()
