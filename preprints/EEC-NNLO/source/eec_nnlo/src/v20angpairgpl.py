from flint import fmpq
"""Analytically project the chart shift before adding Qtri and the raw four-leg insertion."""
from functools import lru_cache
from pathlib import Path
import json,gzip
import numpy as np
import sympy as sp
from v20angcv import root,read,w
H,A,B,Z2,Z3,Z4,F,N,f=sp.symbols('H A B Z2 Z3 Z4 F N f')
col=(F**2,F*N,N**2,F*f,N*f)
legs=('q','g','qq','qg')
def prod(x,y,d=3):
    return [sum(x[j]*y[i-j] for j in range(i+1)if j<len(x) and i-j<len(y))for i in range(d+1)]
def exp(v):
    return [v**k/sp.factorial(k)for k in range(4)]
@lru_cache(None)
def polynomials():
    # M(b)=T(b) k exp[b(H+A+B)] is restored below. All rows multiply the external C_F.
    old=read('v20angdirect')
    hard=[sum(c*sp.sympify(a)for c,a in zip(col,t))for t in old['hard'][2:]]
    jets=read('v19jets')['jets']
    J=[sp.S.Zero]*3
    for leg,L,n in zip(legs,(2*(H+A-B),2*(A+B-H),2*H,2*A),(2,1,1,2)):
        arr=[sum(c*sp.sympify(a)for c,a in zip(col,t))for t in jets[leg]]
        U=prod(arr,exp(L),2)
        J=[a+n*b for a,b in zip(J,U)]
    # Use charge-conjugation invariance only after restoring the phase.
    assert not sp.expand(J[0]-hard[0])
    K=[1,0,-Z2/2,Z3/3]
    Y=[1,0,-Z2,2*Z3]
    R=prod(Y,[1,-2,4,-8])
    z3=[sp.Rational(1,3),-sp.Rational(2,9),sp.Rational(4,27),-sp.Rational(8,81)]
    q0=prod(R,[sp.Rational(-3,2),sp.S.Half])
    g1=prod([sp.S.Half,sp.S.Half],z3);g1[0]-=2
    g0=prod(R,g1)
    zz=[-t for t in z3];zz[0]+=1
    p0=prod(R,zz)
    q=[2*(Y[i+1] if i<2 else 2*Z3)+q0[i] for i in range(3)]
    g=[2*(Y[i+1] if i<2 else 2*Z3)+g0[i] for i in range(3)]
    V=[2*F*x+N*(y+z-x)for x,y,z in zip(exp(H),exp(A),exp(B))]
    U=[V[0]]+[a+2*F*b+N*c for a,b,c in zip(V[1:],q,g)]
    coef=prod([sp.sympify(x,locals={"N":N,"F":F,"f":f})for x in old['insG']],U)
    diag=prod([sp.sympify(x,locals={"N":N,"F":F,"f":f})for x in old['insD']],[0]+[f*p for p in p0[:3]])
    ext=prod(K,[a+b for a,b in zip(coef,diag)])
    scaled=[ext[0]]+[ext[i+1]+J[i]-hard[i]for i in range(3)]
    full=prod(prod(K,exp(H+A+B)),scaled)
    # (T0+b*T1)*sum full_j b^(j-3), T1=+A/B+B/A+2 with A,B as invariants here.
    return [sp.Poly(sp.expand(p),F,N,f,H,A,B,Z2,Z3,Z4,domain=sp.QQ)for p in (full[3],full[2])]
def physical():
    import v20vv_source as v
    values=(v.F,v.C,v.f,v.lw,v.ly,v.lz,v.p/6,v.u,v.p**2/90)
    acc=v.RING.constant(0)
    for tree,P in zip([v.tree[0],-v.tree[1]],polynomials()):
        for e,c in P.terms():
            u=tree*fmpq(int(c.p),int(c.q))
            for z,k in zip(values,e):
                if k:u*=z**k
            acc+=u
    return acc
def angular_table():
    import v20hard_build as v
    src=v.project(physical())
    basis,index=v.basis_for(src)
    co={};rows=[]
    for key in v.op.COLS[:5]:
        blocks=v.reduce.summarize_terms(src[key],index,basis['edges'])
        rows.append(['operator',0,key,v.reduce.records(blocks,co)])
    return dict(rows=rows,bases={'operator':basis},coefficients=list(co),
                interpretation='K=J_2-A_hard,0+insert(B4_old)_0. Add Qtri,0 and subtract insert(B4_raw)_0 to obtain H5-B-Qpair,0.')
def cmoment():
    import v20hard_c as v
    ring=v.CTX
    vals=(v.lw,v.ly,v.lz,v.p/6,v.u,v.p**2/90)
    rows={key:ring.constant(0) for key in v.hard.COLORS[:5]}
    for tree,P in zip([v.tree,v.y*v.iz+v.z*v.iy+2],polynomials()):
        for e,c in P.terms():
            key=v.hard.COLORS[v.build.op.COL_EXP.index(e[:3])]
            x=tree*fmpq(int(c.p),int(c.q))
            for a,k in zip(vals,e[3:]):
                if k:x*=a**k
            rows[key]+=x
    g,m=(v.hard._private(s) for s in ('amplitude_qqg','amplitude_qqg_moments'))
    terms={k:v.records(p) for k,p in rows.items()}
    m.terms_for=g.terms_for=lambda k:terms[k]
    m.reduction=g.reduction
    expr={k:sp.expand(6*m.outer(m.calc('zz',k)).subs(sp.Symbol('G21'),sp.pi**2/12))for k in rows}
    vals=m.numerical(sp.Matrix(list(expr.values())),dps=40)
    return dict(expression={k:str(p)for k,p in expr.items()},decimal=[str(x)for x in vals])
if __name__=='__main__':
    import time
    t=time.perf_counter()
    print([len(a.terms())for a in polynomials()],flush=True)
    table=angular_table()
    print('angle',len(table['coefficients']),time.perf_counter()-t,flush=True)
    s=json.dumps(table,separators=(',',':'),default=int).encode('utf8')
    (root/'results/v20angpairgpl.json.gz').write_bytes(gzip.compress(s,mtime=0))
    C=cmoment()
    print('C',C['decimal'],time.perf_counter()-t,flush=True)
    (root/'results/v20angpairgpl_cm.json').write_text(json.dumps(C,indent=1)+'\n',encoding='utf8')

