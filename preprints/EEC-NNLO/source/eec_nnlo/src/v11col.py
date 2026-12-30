"""Integrated-ready four-leg dipoles from the complete single-soft residue, bare CDR."""
from v8ideal import rrblocks,edges,C,Q,Counter,defaultdict,combinations,root,json,log
from flint import fmpq_mpoly_ctx
from itertools import permutations,product
from functools import cache
from math import prod
import v4b_tree as ft
from singlet_born import numerator
T=fmpq_mpoly_ctx.get(('s12','s13','s14','s23','s24','s34','eps'))
s=T.gens()[:6]
e=T.gen(6);D=4-2*e
o=T.constant(0)
pairs=list(combinations(range(4),2))
def edge(i,j):return pairs.index(tuple(sorted((i,j))))
@cache
def mass(m):return sum(t for (i,j),t in zip(pairs,s) if m>>i&1 and m>>j&1)
def relabel(perm):
    maps=[s[edge(perm[i],perm[j])]for i,j in pairs]
    masks=[sum(1<<perm[i] for i in range(4)if m>>i&1)for m in range(16)]
    return maps,masks
def ring():return defaultdict(lambda:o)
def nested():return defaultdict(ring)
def add(r,p,t=1):
    for k,v in p.items():
        if v:r[k]+=v*t
def trace4():
    data=nested()
    # first diagonal physical square, Ward completion is +ghost
    M=ft.ordered(2,3)
    maps=[s[pairs.index(p)]if p in pairs else o for p in edges]
    for a,b in product(M,repeat=2):
        for n,P,d in ft.trace(a,b):
            data['M'][tuple(sorted(d))]-=P.compose(*maps)*D**n/128
    for tag,d,n,p in ft.rows():
        k=tuple(sorted(d))
        q=p.compose(*s)*D**n
        data[('F','A','A','D','E')[tag]][k]+=q
        if tag==2:data['M'][k]+=q
    maps,masks=relabel((0,1,3,2))
    for k,p in data['M'].items():
        data['N'][tuple(sorted(masks[m]for m in k))]+=p.compose(*maps,e)
    u=ring()
    for k,t in zip('MNFA',[1,1,-1,-2]):add(u,data[k],t)
    assert not clear(u)[0]
    for i,j in product([0,1],repeat=2):
        maps,masks=relabel((i,1-i,j+2,3-j))
        k=tuple(sorted(masks[m]for m in (3,12,13,7)))
        data['S'][k]+=(-1)**(i+j)*numerator(*maps,D)
    return data
def operator(src,k):
    if src=='RRg':
        if k==0:return {'FFF':{'F':2},'FFA':{'F':-2,'A':2},'FAA':{'F':Q(1,2),'A':-1}}
        if k==5:return {'FAA':{'F':Q(1,2),'A':1}}
        return {'FFA':{'F':1},'FAA':{'F':-Q(1,2),('M' if k in (1,4) else 'N'):Q(1,2)}}
    if src=='RRq':
        if k in (0,5):return {'FFf':{'D':2},'FAf':{'D':-1}}
        return {'FAf':{'D':Q(1,2)}}
    if src=='RRi':
        return {c:{'E':t}for c,t in zip(('FFF','FFA','FAA'),(-2,3,-1) if k in (1,4) else (2,-2,Q(1,2)))}
    assert src=='RRs'
    return {} if k in (0,5) else {'S':{'S':Q(-1 if k in (1,4) else 1,16)}}
def predict(src,data):
    z=nested()
    for k in range(6):
        for c,r in operator(src,k).items():
            for key,t in r.items():add(z[k,c],data[key],t)
    return z
def soft5(src):
    # gluon assignments for RRg; RRq and RRi are anchor representatives
    reps=list(permutations([2,3,4])) if src=='RRg' else [(2,3,4)]
    raw=defaultdict(lambda:defaultdict(lambda:C.constant(0)));r=nested()
    for c,w,F,p in rrblocks(src):
        for j,b in enumerate(w.coeffs()):
            if b:raw[c,j][tuple(sorted(F))]+=b*p
    for qid in range(2 if src=='RRg' else 4):
        z=[o if qid in ij else s[edge(*(v-(v>qid) for v in ij))] for ij in edges]
        for r0 in raw.values():
            for F,p in r0.items():
                power=sum((m>>qid)&1 for m in F if m.bit_count()==2)
                assert power<=2
                if power==2:assert not p.compose(*z),(src,qid,F)
    for tail in reps:
        perm=(0,1)+tail
        maps=[s[edge(perm[i],perm[j])]if 4 not in (perm[i],perm[j]) else o for i,j in edges]
        masks=[sum(1<<perm[i]for i in range(5) if m>>i&1)for m in range(32)]
        for (c,n),q in raw.items():
            for F,p in q.items():
                if not p:continue
                ids=tuple(sorted(masks[m]&15 for m in F))
                L=[i.bit_length()-1 for i in ids if i.bit_count()<2]
                assert len(L)<=2
                if len(L)!=2:continue
                u=p.compose(*maps)
                if not u:continue
                key=edge(*L) if L[0]!=L[1] else -1-L[0]
                r[key,c][tuple(m for m in ids if m.bit_count()>=2)]+=u*e**n/(2 if src=='RRg' else 1)
    return r
def clear(r):
    v={k:t for k,t in r.items()if t}
    masks=sorted(set(m for k in v for m in k),key=lambda m:len(mass(m)))
    den=[]
    for m in masks:
        mx=max((k.count(m)for k in v),default=0)
        if not mx:continue
        den.extend([m]*mx)
        u=ring()
        for k,t in v.items():
            if t:u[tuple(j for j in k if j!=m)]+=t*mass(m)**(mx-k.count(m))
        v={k:t for k,t in u.items() if t}
    return v.get((),o),tuple(den)
def verify(data):
    out={}
    for src in ('RRq','RRi','RRs','RRg'):
        a=soft5(src);b=predict(src,data)
        log(src,'soft',sum(map(len,a.values())))
        for k,c in sorted(set(a)|set(b)):
            r=a[k,c].copy()
            if k>=0:add(r,b[k,c],-s[k])
            p,den=clear(r)
            if p:
                left=clear(a[k,c])[0]
                log('fail',k,c,len(p),str(p)[:75],str(left)[:75])
                continue
            out[f'{src}_{k}_{c}']=[len(a[k,c]),len(b[k,c]),len(den)]
        assert sum(k.startswith(src)for k in out)==len(set(a)|set(b)),src
    return out
def decomp():
    import sympy as sp
    F,A,f=sp.symbols('F A f')
    G,GA,M,N,Z,E,S=sp.symbols('GF GA M N D E S')
    vec=dict(zip('FAMNDES',(G,GA,M,N,Z,E,S)))
    colors={'FFF':F**3,'FFA':F**2*A,'FAA':F*A**2,'FFf':F**2*f,'FAf':F*A*f,'S':1}
    def op(src):
        return [sum(colors[c]*vec[k]*sp.Rational(str(t)) for c,q in operator(src,j).items() for k,t in q.items()) for j in range(6)]
    Cas=[F,F,A,A]
    fsrc={'RRg':F**2*G+F*A*GA,'RRq':F*f*Z,'RRi':F*(F-A/2)*E,'RRs':0}
    for src in fsrc:
        for i in range(4):
            total=sum(p for pair,p in zip(pairs,op(src))if i in pair)
            ci=Cas[i]if src=='RRg' else F
            assert sp.expand((total-2*ci*fsrc[src]).subs(N,G+2*GA-M))==0
    L=sp.symbols('l12 l13 l14 l23 l24 l34')
    V=sp.symbols('E12 E13 E23')
    a,b,c=V
    q=op('RRg')
    ans=sum(p*l for p,l in zip(q,L)).subs({G:a,M:c,N:b,GA:(b+c-a)/2})
    C0=[2*F-A,A,0,A,0,0]
    U=sum(v*l for v,l in zip(C0,L))
    w=0
    for j,y in zip((0,1,3),V):
        k,l=pairs[j]
        w+=F*C0[j]*y*(U+A*(L[edge(k,3)]+L[edge(l,3)]-L[j]))/2
    assert sp.expand(ans-w)==0
    # Invariants H, R, W denote powers of qqbar, qg, qbarg. 
    H0,R,W,Xa,Xb,B=sp.symbols('H R W Xa Xb B')
    def val(src,weights,rep):
        return sum(p*l for p,l in zip(op(src),weights)).subs(rep)
    wq=[H0*Xa,B,R*Xa,H0*Xb,W,R*Xb]
    wg=[H0,R*Xa,R*Xb,W*Xa,W*Xb,B]
    u=(2*F-A)*H0+A*(R+W)
    v=(2*F-A)*H0+A*R
    P=F**2*(u+v*(Xa-1)+A*B)+F*A*v*(Xb-Xa)/2
    assert sp.expand(val('RRg',wq,{M:1,N:0,G:1,GA:0})-P)==0
    for src,g,k in [('RRg',A,A),('RRq',f,2*F-A)]:
        P=F*g*(u+(Xa+Xb-2)*A*(R+W)/2+k*B)
        assert sp.expand(val(src,wg,{M:1,N:1,G:0,GA:1,Z:1})-P)==0
    return dict(Casimir=16,soft4=True,split=['q13','gg34','qq34'])
def run():
    data=trace4()
    info=verify(data)
    from v11colface import check,softcheck
    return dict(note='See derivations/v11col.md. Bare four-parton dipoles, D=4-2*eps. All hard legs kept symbolic.',basis=list(T.names()),edges=[''.join(str(a+1)for a in p)for p in pairs],
                operators={src:[{c:{k:str(w)for k,w in v.items()}for c,v in operator(src,i).items()}for i in range(6)] for src in ('RRg','RRi','RRq','RRs')},
                table={k:[[list(E),[[list(map(int,m)),str(q)] for m,q in v.terms()]] for E,v in r.items()if v] for k,r in data.items()},
                single_soft=info,nested=decomp(),split=check(data),soft4=softcheck(data))
def read():
    data=json.loads((root/'results/v11col.json').read_text())
    return {k:{tuple(E):T.from_dict({tuple(m):Q(q)for m,q in v})for E,v in r}for k,r in data['table'].items()}
if __name__=='__main__':
    (root/'results/v11col.json').write_text(json.dumps(run(),separators=(',',':'))+'\n')
