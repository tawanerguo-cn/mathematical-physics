"""Exact sub-subleading-colour five-body hard projection in independent invariants."""
from collections import defaultdict
from math import prod
from pathlib import Path
import json
from abel5_poly import dot,by_dimension,load
from pure5_archive import kernels
from cdri5_identity import ZERO,mass,certify
from v5ad import mask
ROOT=Path(__file__).resolve().parents[1]
def difference():
    merged=defaultdict(lambda:ZERO)
    k=by_dimension(4)
    for i,j,sign,mult,name,v in load()[0]:
        d=tuple(sorted(v[1:4]+v[5:]))
        merged[d]+=sign*mult*sum(c*prod(dot(v[a],v[b]) for a,b in w) for c,w in k[name])
    norm,rows=kernels()[0][2]
    assert norm==1
    for den,num in rows:
        d=tuple(sorted(mask(m) for m,n in den for _ in range(n)))
        merged[d]-=32*sum(c*prod(mass(mask(m))**n for m,n in t) for c,t in num)
    return {k:v for k,v in merged.items() if v}

def run():
    report=certify(difference(),True)
    (ROOT/'results/v5c_identity.json').write_text(json.dumps(report,indent=1)+'\n')
if __name__=='__main__':run()
