"""Polynomial UV and infrared checks for the vector singlet CDR box.
All six invariants independent. Denominators are restored after summing words.
"""
from collections import defaultdict
from itertools import combinations
from math import prod
from pathlib import Path
import json,hashlib,gzip
from flint import fmpq,fmpq_mpoly_ctx
from v4q_ibp import load
ROOT=Path(__file__).resolve().parents[1]
NAMES=('s12','s13','s14','s23','s24','s34','D','x')
Q=fmpq_mpoly_ctx.get(NAMES)
T=fmpq_mpoly_ctx.get(NAMES+('l2','p1','p2','p3','p4'))
edges=tuple(combinations(range(4),2))
*s,D,x=Q.gens()
sij={(i,j):sum((r for r,e in zip(s,edges) if tuple(sorted((i,j)))==e),Q.constant(0))
     for i in range(4) for j in range(4)}
def mass(m):
    return sum((q for (i,j),q in zip(edges,s) if m>>i&1 and m>>j&1),Q.constant(0))

def uv(E):
    """Angular average of rank four divided by (l^2)^2, multiplied by D(D+2)."""
    r,*b=E
    if 2*r+sum(b)!=4:return Q.constant(0)
    L=[i for i,v in enumerate(b) for _ in range(v)]
    if r==2:return D*(D+2)
    if r==1:return 2*(D+2)*sij[tuple(L)]
    a,b,c,d=L
    return 4*(sij[a,b]*sij[c,d]+sij[a,c]*sij[b,d]+sij[a,d]*sij[b,c])

def coll(R,m):
    """l = -P_R - x P_m. m=0 is a soft test."""
    v=[Q.constant(R>>j&1)+x*(m>>j&1) for j in range(4)]
    l2=sum((v[i]*v[j]*q for (i,j),q in zip(edges,s)),Q.constant(0))
    lp=[-sum((sij[i,j]*v[j] for j in range(4)),Q.constant(0)) for i in range(4)]
    return (*s,D,x,l2,*lp)
def run(save=True):
    obj=load('test_box_kernel')
    common=sorted(set(m for _,ext,_,_ in obj['rows'] for m in ext))
    mult=fmpq(*obj['multiplier'])
    box=defaultdict(lambda:T.constant(0))
    highest=Q.constant(0)
    for _,ext,masks,ts in obj['rows']:
        assert len(ext)==len(set(ext))
        fac=mult*prod((mass(m) for m in common if m not in ext),start=Q.constant(1))
        raw={}
        by=defaultdict(dict)
        for p,q,d,*e in ts:
            ee=(*e[:6],d,0)
            E=tuple(e[6:])
            assert 1<=2*E[0]+sum(E[1:])<=4
            raw[ee+E]=by[E][ee]=fmpq(p,q)
        assert len(raw)==len(ts)
        box[tuple(masks)]+=T.from_dict(raw)*fac.compose(*T.gens()[:len(NAMES)])
        highest+=fac*sum((uv(E)*Q.from_dict(c) for E,c in by.items() if 2*E[0]+sum(E[1:])==4),Q.constant(0))
    col=soft=0
    for w,z in box.items():
        assert z
        for r in w:
            assert not z.compose(*coll(r,0)),(w,r)
            soft+=1
        for r,t in zip(w,w[1:]):
            if t-r in (4,8):
                assert not z.compose(*coll(r,t-r)),(w,r,t)
                col+=1
    at4=(*s,Q.constant(4),x)
    assert not highest.compose(*at4)
    assert highest
    ev=-highest.derivative(6).compose(*at4)/12
    print('soft',soft,'collinear',col,'uv terms',len(highest),'ev terms',len(ev))
    assert not highest.compose(*(*s,Q.constant(2),x))
    def encode(poly):
        return [[int(c.p),int(c.q),*map(int,e)] for e,c in poly.terms()]
    report={'sha256_decompressed':hashlib.sha256(gzip.decompress((ROOT/'results/v4test_box_kernel.json.gz').read_bytes())).hexdigest(),
            'variables':NAMES,'denominator_masks':common,'soft_zero':soft,'collinear_zero':col,
            'D_times_Dplus2_UV':encode(highest),'UV_D4':0,'evanescent_D4':encode(ev)}
    if save:(ROOT/'results/v4test_box_poles.json').write_text(json.dumps(report,separators=(',',':'))+'\n')
    return report

if __name__=='__main__':run()
