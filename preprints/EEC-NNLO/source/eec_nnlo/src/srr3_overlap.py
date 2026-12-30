"""Finite graph certificate and independent high-precision boundary tests, global recoil."""
from itertools import combinations, product
from fractions import Fraction
from mpmath import mp
from pathlib import Path
import json
from singlet_born import Gs
from singlet_eik_wick import ip
ROOT=Path(__file__).resolve().parents[1]
raw=json.loads((ROOT/'results/singlet_eik_wick.json').read_text())
def graphs(a,b,c,d,n):
    g=5
    if n==4:
        return {'born': [((c,d),(a,j)) for j in (c,d)]}
    return {
        'gK': [((c,d),(a,g),(a,j)) for j in (c,d)],
        'Kg': [((c,d),(a,j),(g,k)) for j in (c,d) for k in (a,c,d)],
        'split': [((c,d),(a,g),(b,j)) for j in (c,d)],
        'secondary': [((c,g),(d,g),(a,j)) for j in (c,d)]}
def margin(f,S):
    return len(S)-1-sum(i in S and j in S for i,j in f)
def mean(v,S):
    return Fraction(sum(margin(f,S) for f in v),len(v))
def radiative_trace():
    """One secondary-line current with real emission. Metric sums for both vectors."""
    import sympy as sp
    from singlet_born import wick
    U,X,Y=sp.symbols('U X Y')
    pair={(0,1):U,(0,2):X,(1,2):Y}
    mom=[[0],[1],[2],[0,2],[1,2]]
    def ip(i,j):return sum(pair[tuple(sorted((u,v)))] for u in mom[i] for v in mom[j] if u!=v)/sp.Integer(2)
    def tr(word):
        val=0
        for c,pairs in wick(word):
            edges=list(pairs)
            for h in [5,6]:
                match=[k for k in edges if h in k]
                for k in match:edges.remove(k)
                if len(match)==1:
                    assert match[0]==(h,h)
                    c*=4
                else:
                    x,y=match
                    edges.append((sum(x)-h,sum(y)-h))
            assert len(edges)==2
            val+=4*c*ip(*edges[0])*ip(*edges[1])
        return sp.expand(val)
    # symbols 5,6 for the real and time-like vector, respectively
    parts=[((5,3,6),1/X),((6,4,5),-1/Y)]
    val=sp.cancel(sum(u*v*tr((0,)+a+(1,)+b[::-1]) for a,u in parts for b,v in parts))
    print('radiative decay trace',val)
    assert sp.cancel(val-8*((U+X)**2+(U+Y)**2)/(X*Y))==0
    return str(val)

def certificate():
    data=[]
    for n in [4,5]:
        subsets=[set(t) for r in range(2,n+1) for t in combinations(range(1,n+1),r)]
        one='born' if n==4 else 'primary'
        sides=[]
        for a,b,c,d in [(1,2,3,4),(3,4,1,2)]:
            out=[]
            for x,y in [(a,b),(b,a)]:
                for k,v in graphs(x,y,c,d,n).items():
                    assert all(margin(f,S)>=0 for f in v for S in subsets)
                    bad=[sorted(S) for S in subsets if mean(v,S)==0]
                    out.append(dict(tag=k,typ='secondary' if k=='secondary' else one,legs=[x,y,c,d],forests=v,saturated=bad))
            sides.append(out)
        pairs=[]
        for i,A in enumerate(sides[0]):
            for j,B in enumerate(sides[1]):
                if A['typ']!=B['typ']:continue
                def gap(S):return (mean(A['forests'],S)+mean(B['forests'],S))/16
                S=min(subsets,key=gap)
                assert gap(S)>=Fraction(1,96)
                pairs.append(dict(left=i,right=j,least=str(gap(S)),subset=sorted(S)))
        print(n,'legs',len(subsets),'nontrivial subsets',len(pairs),'bound products; least angular margin',min(Fraction(p['least']) for p in pairs))
        data.append(dict(n=n,sides=sides,pairs=pairs))
    # Hall matching, with independent brute-force check for each subset of denominator slots
    masks=[3,3,12,12,17,18,20,24]
    checks=0
    for _,_,_,d in raw['diagrams']:
        assert len(d)==6 and sum(v in masks[-4:] for v in d)<=2
        for r in range(1,7):
            for subset in combinations(d,r):
                checks+=1
                assert sum(any(a&h==h for a in subset) for h in masks)>=r
        for a in d:
            if a not in masks[-4:]:
                assert (a&15).bit_count()>=2
    print('Hall inequalities',checks)
    return dict(angular=data,hall_checks=checks,decay_trace=radiative_trace())

# High-precision rational trace from precomputed Wick records, independent of the polynomial truncation.
def trace(s):
    dot={}
    def v(a,b):
        if (a,b) not in dot:dot[a,b]=mp.fdot(s,ip(a,b))
        return dot[a,b]
    t=mp.mpf(0)
    for sign,m,sig,d in raw['diagrams']:
        y=mp.fsum(c*mp.fprod(v(m[i],m[j]) for i,j in w) for c,w in raw['kernels'][','.join(map(str,sig))])
        t+=sign*y/mp.fprod(v(h,h)/2 for h in d)
    return t/8
def generate(a,b,r,s,f):
    p=mp.sqrt((1-a-b)*(1+a+b)*(1-a+b)*(1+a-b))/2
    E=(1+a*a-b*b)/2
    F=1-E
    c=2*r-1;d=2*s-1
    u=a*mp.sqrt(r*(1-r));v=b*mp.sqrt(s*(1-s))
    j=v*mp.cos(2*mp.pi*f);k=v*mp.sin(2*mp.pi*f)
    return [[(E+p*c)/2,u,0,(p+E*c)/2],
            [(E-p*c)/2,-u,0,(p-E*c)/2],
            [(F+p*d)/2,j,k,-(p+F*d)/2],
            [(F-p*d)/2,-j,-k,-(p-F*d)/2]]
def test(t,case):
    A,B,R,S,F=map(mp.mpf,['.26','.32','.34','.63','.21'])
    a,b,r,s,f=A,B,R,S,F
    x=t;z=mp.mpf('.23')
    scale=mp.mpf(1)
    if case in ('soft+12','soft+12+34','soft+12+g1','12+34','hardg+12+g1','soft+q1'):
        a=t;scale*=t*t
    if case in ('soft+12+34','12+34'):
        b=t;scale*=t*t
    if case in ('soft+g1','soft+12+g1','hardg+12+g1'):
        z=t*t;scale*=t*t
    if case=='soft+q1':
        r=t*t;scale*=r
    if case=='soft+34soft':
        b=t;a=1-3*t;scale*=t**4
    if case in ('12+34','hardg+12+g1'):
        x=mp.mpf('.41')
    p=generate(a,b,r,s,f)
    E=[i[0] for i in p]
    dirs=[mp.matrix(i[1:])/i[0] for i in p]
    h=dirs[0]
    # Unit transverse vector along y, orthogonal to h in the x,z plane.
    n=(1-2*z)*h+2*mp.sqrt(z*(1-z))*mp.matrix([0,1,0])
    r5=[(1-mp.fdot(v,n))/2 for v in dirs]
    pairs=list(combinations(range(4),2))
    H={(i,j):2*E[i]*E[j]*(1-mp.fdot(dirs[i],dirs[j])) for i,j in pairs}
    hard=list(H.values())
    assert abs(sum(hard)-1)<mp.mpf('1e-75')
    s5={(i,j):v*(1-x) for (i,j),v in H.items()}
    for i in range(4):s5[i,4]=2*E[i]*x*r5[i]
    tree=trace([s5[k] for k in combinations(range(5),2)])
    eik=-4*sum(s5[i,j]*(-1)**(i+j)/(s5[i,4]*s5[j,4]) for i in (0,1) for j in (2,3))
    soft=eik*Gs(*hard)
    def W(I,m):
        y=[sum(t for k,t in I.items() if i in k) for i in range(m)]
        return 3*sum(t*(1-t/(y[i]*y[j])) for (i,j),t in I.items())
    real=x*x*tree*W(s5,5)
    sub=x*x*soft*W(H,4)
    # x^2 includes one power from phase space and one for logarithmic bins.
    return dict(t=mp.nstr(t,4),x=mp.nstr(x,5),x2_real=mp.nstr(real,16),x2_soft=mp.nstr(sub,16),
                rel=mp.nstr(abs(real/sub-1),14),diff=mp.nstr(real-sub,16),logbin=mp.nstr(scale*(real-sub),16))
def mixed_laurent():
    """Exact local counterexample to uniform relative soft approximation."""
    from flint import fmpq_series as S, fmpq as F, ctx
    from singlet_born import numerator
    from math import prod
    prev=ctx.cap
    ctx.cap=32
    T=S([0,1]);H=F(1,2)
    E=H
    m=(1-4*T*T).sqrt()/2
    # a=b=x=T. r=1/5, s=9/25, v=1/5, cos(phi)=3/5.
    c=-F(3,5);d=-F(7,25)
    u=F(2,5)*T;w=F(12,25)*T
    j=F(3,5)*w;k=F(4,5)*w
    p=[[(E+m*c)/2,u,0,(m+E*c)/2],
       [(E-m*c)/2,-u,0,(m-E*c)/2],
       [(E+m*d)/2,j,k,-(m+E*d)/2],
       [(E-m*d)/2,-j,-k,-(m-E*d)/2]]
    n=[F(3,5)*v/p[0][0] for v in p[0][1:]]
    n[1]+=F(4,5)
    def dot(a,b):return sum(i*j for i,j in zip(a,b))
    I={(i,j):2*(p[i][0]*p[j][0]-dot(p[i][1:],p[j][1:])) for i,j in combinations(range(4),2)}
    V={ij:v*(1-T) for ij,v in I.items()}
    for i in range(4):V[i,4]=T*(p[i][0]-dot(n,p[i][1:]))
    sij=[V[k] for k in combinations(range(5),2)]
    def W(I,m):
        y=[sum(t for k,t in I.items() if i in k) for i in range(m)]
        return 3*sum(t-(t*t)/(y[i]*y[j]) for (i,j),t in I.items())
    def y(i,j):return sum(t*q for t,q in zip(sij,ip(i,j)) if q)
    vals={}
    def v(i,j):
        if (i,j) not in vals:vals[i,j]=y(i,j)
        return vals[i,j]
    # Multiply both x^2-weighted terms by T^12 before divisions.
    tree=S([0])
    for sign,M,sig,den in raw['diagrams']:
        P=sum(c*prod(v(M[i],M[j]) for i,j in dyads) for c,dyads in raw['kernels'][','.join(map(str,sig))])
        D=prod(v(h,h)/2 for h in den)
        tree+=sign*(P*T**14)/D
    bare=tree/8
    tree=bare*W(V,5)
    a,b,c,d,e,f=I.values()
    def h(b,c,d,e):return (T**12*numerator(a,b,c,d,e,f))/(a*f*(b+c+f)*(a+b+d))
    gs=h(b,c,d,e)-h(d,e,b,c)-h(c,b,e,d)+h(e,d,c,b)
    K=-4*sum(T**2*V[i,j]*(-1)**(i+j)/(V[i,4]*V[j,4]) for i in (0,1) for j in (2,3))
    soft=K*gs*W(I,4)
    def lead(y):
        n=y.valuation()
        assert n<y.prec-1
        return dict(exponent=n-12,coefficient=str(y[n]),known_below_order=y.prec-12)
    out=dict(real=lead(tree),soft=lead(soft),diff=lead(tree-soft))
    out.update(bare=lead(bare),bare_soft=lead(K*gs))
    print('exact x=a=b=t',out,flush=True)
    assert out['real']['exponent']<out['soft']['exponent']
    ctx.cap=prev
    return out

def run():
    mp.dps=100
    data=certificate()
    data["mixed_laurent"]=mixed_laurent()
    data['paths']={}
    for case in ['soft','soft+g1','soft+12','soft+12+34','soft+12+g1','soft+q1','soft+34soft','12+34','hardg+12+g1']:
        rows=[test(mp.mpf(10)**(-k),case) for k in [2,4,6,8,10]]
        v=[mp.mpf(x['logbin']) for x in rows]
        slope=mp.log10(abs(v[-2]/v[-1]))/2
        print(case,'last rel',rows[-1]['rel'],'log-bin',rows[-1]['logbin'],'last power',mp.nstr(slope,8),flush=True)
        assert slope>mp.mpf('.35')
        data['paths'][case]=dict(samples=rows,last_power=mp.nstr(slope,10))
    (ROOT/'results/srr3_overlap.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':run()
