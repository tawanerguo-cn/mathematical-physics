"""Exact finite parts of the matched H3 moments from the Dalitz triangle."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import factorial
from pathlib import Path
import json,sys,time
import sympy as s
import v20hard_c as hc
from amplitude_antenna import select
from moments_gpl import shuffle
from v20mzv import hpl

ROOT=hc.hard.ROOT
RESULTS=ROOT/'results'
DIR=ROOT/'build/v20h3fp'
COLORS=hc.hard.COLORS
CAT={'FFF':{'C':8},'FFA':{'B':-4,'C':-8},'FAA':{'A':2,'B':2,'C':2},
     'FFf':{'E':-8},'FAf':{'D':4,'E':4},'Fff':{'F':8}}
Z3=s.zeta(3)
m=hc.hard._private('amplitude_qqg_moments')
g=hc.hard._private('amplitude_qqg')
K,v=m.K,m.v


def checkpoint(color):
    # The three spellings FFF, FFf and Fff collide on Windows.
    return DIR/f'{COLORS.index(color)}_{color}.json'


def save(path,x):
    path.parent.mkdir(exist_ok=True,parents=True)
    tmp=path.with_suffix('.part')
    tmp.write_text(json.dumps(x,indent=1,allow_nan=False)+'\n',encoding='utf8')
    tmp.replace(path)


@lru_cache(None)
def operators():
    return hc.operators()


@lru_cache(None)
def source(color):
    terms=defaultdict(Fraction)
    def add(block,factor):
        for e,hg,c,p,z in block:terms[e,hg,p,z]+=factor*c
    add(hc.records(operators()[color]),1)
    for ch,w in CAT[color].items():
        for label in ['20','11']:add(select(ch+label),w)
    return [(e,hg,c,p,z) for (e,hg,p,z),c in terms.items() if c]


g.terms_for=source


@lru_cache(None)
def lower(w,n,k):
    """Coefficient of r^n log(r)^k in the GPL with poles 0,1,v,v-1."""
    if n<0 or k>len(w):return K.zero
    if n==0:return K.one/factorial(k) if w==(0,)*k else K.zero
    if not w:return K.zero
    if not w[0]:rhs=lower(w[1:],n,k)
    else:rhs=-sum((lower(w[1:],j,k)*m.poles[w[0]]**(j-n)for j in range(n)),K.zero)
    return (rhs-(k+1)*lower(w,n,k+1))/n


def out():
    return defaultdict(lambda:K.zero)


def acc(dst,poly,mult,c):
    if not mult:return
    for w,q in poly.items():
        if not q:continue
        for part in s.Add.make_args(s.expand(c*q)):
            coef,base=part.as_coeff_Mul()
            assert coef.is_Rational
            dst[w,base]+=mult*K(coef)


def inner(R,swap,c,dst):
    """Two tangential endpoints. A cubic lower pole needs two Taylor orders."""
    for i in reversed(range(len(R))):
        for (a,n),scale in R[i].items():
            if not scale:continue
            if n==-1:
                acc(dst,m.top(swap,i,a),scale,c)
                continue
            j=n+1
            coef=scale/j
            b=m.poles[a] if a>=0 else K.zero
            assert not (a==2 and j<0) and (a!=0 or j>=-2),(a,j)
            acc(dst,m.top(swap,i),coef*(v-b)**j,c)
            if b:acc(dst,m.bottom(swap,i),-coef*(-b)**j,c)
            elif j<0:
                for w,poly in m.expansion(swap,i):
                    acc(dst,poly,-coef*lower(w,-j,0),c)
            for k,ii,h,q in m.MAT:
                if ii!=i or k==6:continue
                ell=m.KEYS[swap][k]
                if ell is None:continue
                for key,t in m.shifted(a,j,ell).items():R[h][key]-=q*coef*t


def triangle(color):
    """Unregulated finite parts plus the complete single-edge residues."""
    m.ST,m.IDX,m.MAT=g.reduction(color)
    assert not any(not h and len(b)==4 and set(b)<={0,3} for h,b in m.ST)
    for f in (m.bottom,m.expansion,m.top,m.bottom1):f.cache_clear()
    terms=source(color)
    bulk=[out(),out()]
    edge=defaultdict(out)
    for swap in [0,1]:
        order=(1,0,2,4,3,5) if swap else tuple(range(6))
        for p2,z3 in sorted(set((p,z) for _,_,_,p,z in terms)):
            c=s.pi**(2*p2)*Z3**z3
            R0=[out()for _ in m.ST]
            R1=[out()for _ in m.ST]
            for e,hg,f,p,z in terms:
                if (p,z)!=(p2,z3):continue
                C=-K(f.numerator)/f.denominator/8
                exp=tuple(e[j]for j in order)
                i=m.IDX[hg]
                for key,t in m.rational(exp).items():R1[i][key]+=t*C
                for k,b in enumerate([v*(1-v),v,-K.one]):
                    for key,t in m.rational((exp[0]+k,)+exp[1:]).items():R0[i][key]+=b*t*C
            for i,r in enumerate(R1):
                for (a,n),scale in r.items():
                    if a!=0 or not scale:continue
                    assert -3<=n<0
                    for w,poly in m.expansion(swap,i):
                        for deg in range(n,0):
                            for k in range(len(w)+1):
                                acc(edge[deg,k],poly,scale*lower(w,deg-n,k),c)
            inner(R0,swap,c,bulk[0])
            inner(R1,swap,c,bulk[1])
    residues={}
    for (deg,k),r in edge.items():
        clean={key:q for key,q in r.items() if q}
        if not clean:continue
        assert deg==-1,(color,deg,k,list(clean.items())[:4])
        residues[k]=clean
    return bulk,residues


@lru_cache(None)
def logmult(w,h,side):
    if h==0:return {w:1}
    ans=defaultdict(int)
    for word,c in logmult(w,h-1,side).items():
        for j,a in enumerate([-1,1 if side else -1]):
            for t,times in shuffle((j,),word).items():ans[t]+=a*c*times
    return dict(ans)


def boundary(edge,side):
    """The two equal edges together cancel the factor 1/2 per pair."""
    dst=out()
    for k,rows in edge.items():
        p=(v+(1-v)*(-1)**(k+1)) if side else v*(1-v)
        p*=(-1)**k
        p/=k+1
        for (w,c),q in rows.items():
            for t,z in logmult(w,k+1,side).items():dst[t,c]+=z*p*q
    return dst


def outer(rows):
    table=defaultdict(int)
    for (w,c),q in rows.items():
        if q:table[w]+=c*q.as_expr()
    expr=m.outer(table)
    return reduce_words(expr)


@lru_cache(None)
def word(w):
    if set(w)<={0,1}:return hpl(6)(w)
    return s.Symbol('G'+''.join('M' if a==-1 else str(a)for a in w))


def reduce_words(expr):
    sub={x:word(tuple(-1 if t=='M'else int(t)for t in str(x)[1:]))for x in expr.free_symbols}
    return s.expand(expr.xreplace(sub))


def one(color,verbose=True):
    st=time.perf_counter()
    def show(*args):
        if verbose:print(color,round(time.perf_counter()-st,2),*args,flush=True)
    bulk,edge=triangle(color)
    show('sizes',len(source(color)),len(m.ST),[len(r) for r in bulk],{k:len(r) for k,r in edge.items()})
    ans={}
    for side,name in enumerate(('M0','M1')):
        B=outer(bulk[side])/2
        show(name,'bulk',B)
        E=outer(boundary(edge,side))
        show(name,'boundary',E)
        X=s.expand(B+E)
        assert not X.has(s.Float)
        val=m.numerical(X,dps=72) if X.free_symbols else X.evalf(64)
        target=hc.read('v20hard_moments')['moments'][name]
        nominal=s.Rational(target['midpoints'][COLORS.index(color)])
        show(name,'result',X,'num',val,'diff',(val-nominal).evalf(6))
        ans[name]=dict(expression=str(X),bulk=str(B),boundary=str(E),decimal=str(val),
                       abs_gap_to_arb_midpoint=str(abs(val-nominal).evalf(8)))
    save(checkpoint(color),ans)
    return ans


if __name__=='__main__':
    for ch in sys.argv[1:]:one(ch)
