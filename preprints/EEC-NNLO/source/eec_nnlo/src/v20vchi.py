"""Hard X,Y principal part of the m=1 balanced cut through b^0."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
if __name__=='__main__':
    from v20rfseven_guard import install
    install(890)
import json,gzip,time
from math import prod
from collections import defaultdict
from itertools import product
from hashlib import sha256
import sympy as s
from v20vchi_sample import ident,ARCHIVE,DST,data0
from v20backm1rv_join import attach
from v20input import colors
OUT=DST/'v20vchi_hardXY.json'
DEG=(((1,0,2),(1,1,2),(2,1,1),(3,1,1)),((1,0,1),(1,1,1),(2,1,1)))
def decode(rows):
    d={tuple(k):s.sympify(v)for *k,v in rows}
    assert len(d)==len(rows)
    return d
def pack(d):
    return [[*k,str(v)]for k,v in sorted(d.items())if v]
def read():
    a=json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    assert a['hi']==0 and len(a['samples'])==12
    A={};B={};stamp=ident()
    for r in a['samples']:
        assert r['sources']==stamp and r['hi']==0
        A[r['chi']]=data0('single',r['single'])
        B[r['chi']]=data0('joint',r['joint'])
    assert sorted(A)==list(range(1,13))
    return A,B
def reconstruct(S,pair):
    """Forward differences at chi=1..12, then Taylor-expand the regularized rational function."""
    deg=DEG[pair]
    off=1 if pair else 2
    d=sum(k for i,j,k in deg)
    def den(x):return prod((x*i+j)**k for i,j,k in deg)
    z=s.Symbol('chi')
    reduced=s.cancel(den(z)/z**off)
    inv=s.series(1/reduced,z,0,3).removeO()
    nodes=list(range(1,13));assert sorted(S)==nodes
    polys=[s.S.One]
    for i in range(1,12):polys.append(s.expand(polys[-1]*(z-i)/i))
    table=[s.Poly(x*inv,z)for x in polys]
    out={};stats=defaultdict(list)
    for c,p in sorted(set().union(*(a.keys()for a in S.values()))):
        bound=p+3+int(pair)+d
        assert 0<=bound<=10
        values=[s.expand(den(t)*S[t].get((c,p),0))for t in nodes]
        diffs=[]
        for j in range(bound+1):
            diffs.append(values[0])
            values=[s.expand(v-u)for u,v in zip(values,values[1:])]
        assert values and not any(values),(c,p,values)
        actual=max((j for j,u in enumerate(diffs)if u),default=-1)
        stats[p].append((bound,actual,len(values)))
        for j in range(3):
            value=s.expand(sum(a*t.nth(j)for a,t in zip(diffs,table)))
            if value:out[c,p,j-off]=value
    report=[dict(p=p,bound=t[0][0],max_degree=max(q[1]for q in t),checks_per_key=t[0][2],keys=len(t))for p,t in sorted(stats.items())]
    return out,report

def assemble(F,P):
    t={('single',c,j-1,p-1):x for (c,p,j),x in F.items()}
    t.update({(k,c,j-2,p-2):x for ((k,c),p,j),x in P.items()})
    raw=attach({((k,c,j),p):x for (k,c,j,p),x in t.items()},0)
    pieces={tag:{}for tag in ('single','xy','xt')}
    total={}
    for c,p,j in product(range(7),range(-5,1),(-3,-2,-1)):
        X,Y,Z=[raw.get(((a,c,j),p),s.S.Zero)for a in pieces]
        if j==-3:
            assert not s.expand(X-2*Y) and not s.expand(X-Z),(c,p,X,Y,Z)
        q=s.expand(X-Y-Z+(Y if j==-3 else 0))
        for key,val in zip(pieces,(X,Y,Z)):
            if val:pieces[key][c,p,j]=val
        if q:total[c,p,j]=q
    return pieces,total

def checks(pieces,H):
    old=json.loads((DST/'v20backm1rv_hardXY.json').read_bytes())
    for d,rows in [(H,old['terms']),*((pieces[k],v)for k,v in old['pieces'].items())]:
        ref=decode(rows)
        assert ref=={k:v for k,v in d.items()if k[1]<0}
    ct=json.loads((DST/'v20backr1t_full.json').read_bytes())
    assert tuple(ct['colors'])==tuple(colors)
    T=decode(ct['terms'])
    for c,p,j in product(range(7),range(-5,1),(-3,-2)):
        a=pieces['xy'if j==-3 else'xt'].get((c,p,j),0)
        b=T.get((c,p,j),0)
        assert not s.expand(a-b),(c,p,j,a,b)
    return {k:s.expand(H.get(k,0)+T.get(k,0))for k in set(H)|set(T)}

def output():
    start=time.perf_counter()
    A,B=read()
    F,fs=reconstruct(A,False)
    P,ps=reconstruct(B,True)
    pieces,H=assemble(F,P)
    V=checks(pieces,H)
    files=(ARCHIVE,DST/'v20backr1t_full.json',DST/'v20backm1rv_hardXY.json')
    hashes=dict(ident(),**{p.name:sha256(p.read_bytes()).hexdigest()for p in files})
    d=dict(scope='n=0, m=1 RV balanced face, b=-epsilon. Physical phase included. Terms=X+Y-XY-Xt-Yt+XYt only. plus_t already adds the two t faces exactly once.',
          colors=colors,b_bounds=[-5,0],chi_bounds=[-3,-1],terms=pack(H),
          pieces={k:pack(v)for k,v in pieces.items()},plus_t=pack(V),chi_samples=sorted(A),
          interpolation=dict(single=fs,joint=ps),
          checks=dict(XYt_and_Xt_against_t=84,all_old_powers_equal=True),hashes=hashes)
    OUT.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print('elapsed',time.perf_counter()-start,'counts',len(H),len(V),flush=True)
    print('finite with t faces',pack({k:v for k,v in V.items()if k[1]==0}),flush=True)
    return d
def evaluate(power=0,chi_power=-1,plus_t=False):
    """Seven stripped analytic coefficients [b^power chi^chi_power] in v20input order."""
    if power not in range(-5,1)or chi_power not in (-3,-2,-1):raise ValueError('principal part through b^0')
    d=json.loads(OUT.read_bytes())
    assert tuple(d['colors'])==tuple(colors)
    values=decode(d['plus_t'if plus_t else'terms'])
    return tuple(values.get((i,power,chi_power),s.S.Zero)for i in range(7))
if __name__=='__main__':output()
