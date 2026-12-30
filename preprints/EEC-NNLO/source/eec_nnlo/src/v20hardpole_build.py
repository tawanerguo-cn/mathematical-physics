"""Finite GPL prefactors for the two separate integrated three-body pole operators.

This generator reads neither the VV coefficients nor an RR/RV sum to obtain
the separate rows. It shares the one-loop 3-parton input with the VV code.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
import gzip
import json
from time import perf_counter
from pathlib import Path
import sympy as sp

import v20hard_build as hb
import v20vv_source as op
import v20vv_build as reduce

ROOT=Path(__file__).resolve().parents[1]
FILE=ROOT/'results/v20hardpole_gpl.json.gz'

def local_sources():
    src=json.loads(hb.SRC.read_text(encoding='utf8'))
    assert tuple(src['colors'])==op.COLS and src['powers']==[-4,-3,-2,-1,0]
    d={str(z):z for z in hb.SYMBOLS}
    def row(t):
        return [sp.Poly(sp.sympify(x,locals=d),*hb.SYMBOLS,domain=sp.QQ)for x in t]
    def terms(k):
        return [row(t) for t in src['terms'][k][:4]]
    rr=terms('rr3')
    soft,col,overlap=map(terms,('soft','collinear','overlap'))
    rv=[[a+b-c for a,b,c in zip(P,Q,R,strict=True)]for P,Q,R in zip(soft,col,overlap,strict=True)]
    assert rv==terms('rv3')
    hs=hb.hard_series()
    def with_phase(raw):
        # expand() expects a fifth order, including h_1 and h_2. Use the
        # shifted copies of earlier coefficients, and never emit a finite part.
        hf,ha,hf1,ha1,hf2,ha2=hb.HS
        pad=[u.diff(hf).as_expr()*hf1+u.diff(ha).as_expr()*ha1+
             v.diff(hf).as_expr()*hf2+v.diff(ha).as_expr()*ha2
             for u,v in zip(raw[3],raw[2],strict=True)]
        return hb.expand(raw+[row(pad)],hs)[:4]
    return {'rr3':with_phase(rr),'rv3':with_phase(rv)}

def fold(poly,n):
    data=defaultdict(lambda:defaultdict(Fraction))
    perms=list(permutations(range(3)))
    maps={p:[op.permute(i,p)for i in range(39)]for p in perms}
    for e,c in poly.terms():
        e=tuple(map(int,e))
        col=op.COLS[op.COL_EXP.index(e[:3])]
        W=tuple(i for i,m in enumerate(e[14:])for _ in range(m))
        assert reduce.opname(W)+2*e[3]+3*e[4]<=n
        E=tuple(e[5+i]-e[8+i]for i in range(3))+tuple(-k for k in e[11:14])
        for p in perms:
            powers=[0]*6
            for i,j in enumerate(p+tuple(k+3 for k in p)):
                powers[j]=E[i]
            w=tuple(sorted(maps[p][i]for i in W))
            data[col][tuple(powers),w,e[3],e[4]]-=4*Fraction(int(c.p),int(c.q))
    return {col:[(e,w,c,k,l)for (e,w,k,l),c in D.items()if c]for col,D in data.items()}

def make():
    t0=perf_counter()
    source={}
    for block,v in local_sources().items():
        for n,poly in enumerate(v):
            for col,items in fold(poly,n).items():
                if items:source[block,n-4,col]=items
    basis,index=hb.basis_for(source)
    co={};rows=[]
    for key,t in sorted(source.items()):
        reduced=reduce.summarize_terms(t,index,basis['edges'])
        records=reduce.records(reduced,co)
        rows.append([*key,records])
        print(*key,len(t),len(co),round(perf_counter()-t0,2),flush=True)
    data=dict(scope="Born dz a^3, b=-epsilon, RR minus I4' and renormalized RV plus I4'. No finite terms.",
              sources={hb.SRC.name:hb.sha(hb.SRC)},powers=[-4,-3,-2,-1],colors=list(op.COLS),
              rows=rows,coefficients=list(co),ratios=op.RATIOS,operator=basis,
              order='[rr3 or rv3, b power, color, [P(T),Q1,Q2,Q3]]. Same rational format as v20vv_gpl.')
    encoded=json.dumps(data,separators=(',',':'),default=int).encode()
    FILE.write_bytes(gzip.compress(encoded,mtime=0))
    print('rows',len(rows),'bytes',FILE.stat().st_size,'sha256',hb.sha(FILE))

if __name__=='__main__':make()
