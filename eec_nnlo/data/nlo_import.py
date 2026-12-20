"""Derive data/nlo_coeffs.json from ancillary file of arXiv:1801.03219v2.
Run: python data/nlo_import.py [path/to/EEC_NLO_supplemental.m].
Pinned input only. Do not interpret arbitrary computer algebra source.
"""
import hashlib
import io
import json
import re
from pathlib import Path
import sys
import tarfile
from urllib.request import urlopen

import sympy as s

SHA = "2995c05e1e8fe500fd63ecd66e0b6e63a7def2ca48aeef77c476ab719856c4e8"
URL = "https://arxiv.org/src/1801.03219v2"
if len(sys.argv) == 1:
    archive = urlopen(URL, timeout=60).read()
    with tarfile.open(fileobj=io.BytesIO(archive), mode='r:*') as f:
        raw = f.extractfile("EEC_NLO_supplemental.m").read()
else:
    raw = Path(sys.argv[1]).read_bytes()
if hashlib.sha256(raw).hexdigest() != SHA:
    raise ValueError("Unrecognized input hash. Inspect source before updating import.")
source = re.sub(r"\(\*.*?\*\)", "", raw.decode(), flags=re.S)
z,r,w,u,L,Z2,Z3,H=s.symbols('z r w u L Z2 Z3 H')
def get(label):
    text = re.search(r"^"+label+r" = (.+?)(?=^\w+ = |\Z)", source, flags=re.S|re.M).group(1)
    text = re.sub(r"g\[(\d),\s*(\d)\]",r"g\1\2", text)
    text = text.replace('Sqrt[1 - z]','w').replace('z^(7/2)','r**7').replace('z^(9/2)','r**9')
    text = text.replace("Log[1 - z]","L").replace("Log[z]","L").replace("Log[2]","H")
    text = text.replace("zeta[2]","Z2").replace("zeta[3]","Z3")
    return s.sympify(''.join(text.split()).replace('^','**'),locals=dict(z=z,r=r,w=w,L=L,Z2=Z2,Z3=Z3,H=H))

tables={}
for name in ("Blc","Bnlc","BNf","Bqq"):
    f=s.expand(get(name))
    gs=sorted(f.free_symbols-{z,r,w},key=str)
    entries={}
    for i in gs+[None]:
        part = f.coeff(i) if i is not None else f.subs(dict.fromkeys(gs,0))
        if i is not None:
            f -= i*part
        else:
            f -= part
        n,d = s.fraction(s.cancel(part))
        k=0
        while d.subs(z,1)==0:
            k+=1
            d=s.cancel(d/(1-z))
        degs,divisor=s.Poly(d,z,r,w).terms()[0]
        if s.Poly(d,z,r,w).length()!=1:
            raise ValueError(d)
        nz,nr,nw=degs
        pp=[int(a)*int(s.sign(divisor)) for a in s.Poly(n,z).all_coeffs()]
        entries[str(i) if i is not None else 'g00']=[pp,int(abs(divisor)),2*nz+nr,2*k+nw]
        assert s.cancel(part - s.Poly(pp,z).as_expr()/(divisor*z**nz*r**nr*w**nw*(1-z)**k)*s.sign(divisor))==0
    assert s.cancel(f)==0
    tables[name]={"exact":dict(sorted(entries.items()))}
    for side in ('0','1'):
        g=get(name+'zto'+side).subs(z,u if side=='0' else 1-u)
        poly=s.Poly(s.cancel(g*u),u,L,Z2,Z3,H)
        mon=[[i-1,j,k,l,m,int(c.p),int(c.q)] for (i,j,k,l,m),c in poly.terms()]
        tables[name][side]=sorted(mon)
out=Path(__file__).with_name('nlo_coeffs.json')
out.write_text(json.dumps({"source_url":URL,"member_sha256":SHA,"coeffs":tables},sort_keys=True,separators=(',',':'))+'\n')
print('Saved',out.name,hashlib.sha256(out.read_bytes()).hexdigest())
