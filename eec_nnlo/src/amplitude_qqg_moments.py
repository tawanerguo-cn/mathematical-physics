"""Exact 2x0 singlet Dalitz integrals with polynomial or z(1-z) event weight."""
import sympy as s
from sympy.polys.fields import field
from collections import defaultdict
from functools import lru_cache
from math import comb
import json,time
from amplitude_qqg import ROOT,reduction,g20,terms_for
from amplitude_gpl import partial_factory
from moments_ggg import times,at_one
from moments_ggg_weight import outer,numerical
K,v=field('v',s.QQ)
poles=[0,K.one,v,v-1]
partial=partial_factory(poles)
ST,IDX,MAT=reduction()
# y=r,w=1-v,x=v-r. Keep dlog(1+w) out by the proved row projection.
KEYS=((0,None,2,1,None,3),(None,0,2,None,1,3))
Z2,Z3=s.zeta(2),s.zeta(3)

def add(A,B,c=1):
    if not c:return
    for w,q in B.items():
        if q:A[w]+=c*q

@lru_cache(None)
def reflected(word):
    return {tuple(1-a for a in word[:j]):at_one(word[j:]) for j in range(len(word)+1)}

@lru_cache(None)
def bottom(swap,i):
    h,g=ST[i]
    if not swap:return reflected(h) if not g else {}
    if h:return {}
    def merge(w):return tuple(int(q in (1,2)) for q in w)
    res=defaultdict(int)
    add(res,reflected(merge(g)))
    for b,k in [((0,3),Z2),((3,0),-Z2),((0,3,3),Z3),((3,0,3),-2*Z3),((3,3,0),Z3)]:
        if g[-len(b):]==b:add(res,reflected(merge(g[:-len(b)])),k)
    return {w:s.expand(q) for w,q in res.items() if q}
@lru_cache(None)
def expansion(swap,i):
    # list of (r-word, polynomial HPL(v) coefficients)
    terms=defaultdict(lambda:defaultdict(int))
    add(terms[()],bottom(swap,i))
    for k,ii,j,c in MAT:
        if ii!=i or k==6:continue
        a=KEYS[swap][k]
        if a is None:continue
        for w,f in expansion(swap,j):add(terms[(a,)+w],f,c)
    return [(w,{u:s.expand(q) for u,q in f.items() if q}) for w,f in terms.items() if f]

@lru_cache(None)
def endpoint(w):
    # dlog differences for 0,1,v,v-1; v is the upper endpoint.
    if not w:return {():s.Integer(1)}
    D={(0,2):0,(0,3):1,(1,2):1,(1,3):2}
    out=defaultdict(int)
    if 3 not in w and 1 not in w:
        out[()]=at_one(tuple(int(a==2) for a in w))
    for j,a in enumerate(w):
        for sign,t in ((1,w[j-1] if j else 2),(-1,w[j+1] if j+1<len(w) else 0)):
            k=D.get(tuple(sorted((a,t))))
            if k is not None:
                for word,q in endpoint(w[:j]+w[j+1:]).items():
                    out[(k,)+word]+=sign*q
    return {k:q for k,q in out.items() if q}

@lru_cache(None)
def top(swap,i,a=None):
    ans=defaultdict(int)
    prefix=() if a is None else (a,)
    for w,poly in expansion(swap,i):
        add(ans,times(endpoint(prefix+w),poly))
    return {w:s.expand(q) for w,q in ans.items() if q}

@lru_cache(None)
def bottom1(swap,i):
    # [r log^0(r)] coefficient from G(0^p,a,0^q;r)
    out=defaultdict(lambda:defaultdict(int))
    for w,f in expansion(swap,i):
        if sum(int(a!=0) for a in w)!=1:continue
        j=next(i for i,a in enumerate(w) if a)
        q=len(w)-1-j
        add(out[w[j]],f,-(-1)**q*comb(j+q,q))
    return out
def weight(name):
    if name=='inclusive':return [((0,)*6,1)]
    if name=='self':return [(tuple(2*int(j==i) for j in range(6)),K.one/4) for i in (3,4,5)]
    if name=='zz':return [((1,1,1,-1,-1,-1),1)]
    if name in ('zz1','zz2'):
        j=int(name[-1])
        return [(tuple(1+j*int(i==a) for i in range(3))+tuple(-(1+j)*int(i!=a) for i in range(3)),K.one/2) for a in range(3)]
    raise KeyError(name)
@lru_cache(None)
def rational(e):
    a,b,c,d,h,k=e
    factor=(1-v)**b*v**h*(-1)**((c+d)%2)
    return {u:f*factor for u,f in partial((a,d,c,k)).items()}
@lru_cache(None)
def shifted(a,n,b):
    e=[0]*4
    e[max(a,0)]+=n
    e[b]-=1
    return partial(tuple(e))

def calc(name='inclusive',channel='S'):
    global ST,IDX,MAT
    if channel!='S' and name not in ('zz','zz1','zz2'):raise ValueError('NS requires dual endpoint suppression')
    ST,IDX,MAT=reduction(channel)
    assert not any(not h and len(g)==4 and set(g)<={0,3} for h,g in ST)
    for f in (bottom,expansion,top,bottom1):f.cache_clear()
    terms=terms_for(channel)
    totals=defaultdict(lambda:defaultdict(lambda:K.zero))
    def acc(poly,scale,c):
        if not scale:return
        for u,g in poly.items():
            if g:
                r,w=(c*g).as_coeff_Mul()
                totals[u][w]+=scale*K(r)
    for swap in [0,1]:
        order=(1,0,2,4,3,5) if swap else tuple(range(6))
        for p2,z3 in sorted(set((p,z) for _,_,_,p,z in terms)):
            c=s.pi**(2*p2)*Z3**z3
            R=[defaultdict(lambda:K.zero) for _ in ST]
            for e,hg,g,p,z in terms:
                if (p,z)!=(p2,z3):continue
                C=-K(g.numerator)/g.denominator/8
                for ew,b in weight(name):
                    exp=tuple(e[j]+k for j,k in zip(order,ew))
                    for key,f in rational(exp).items():R[IDX[hg]][key]+=f*C*b
            for i in reversed(range(len(R))):
                for (a,n),g in R[i].items():
                    if not g:continue
                    if n==-1:
                        acc(top(swap,i,a),g,c)
                        continue
                    m=n+1
                    coef=g/m
                    b=poles[a] if a>=0 else K.zero
                    assert not (a==2 and m<0) and (a!=0 or m>=-1),(a,m)
                    acc(top(swap,i),coef*(v-b)**m,c)
                    if b:acc(bottom(swap,i),-coef*(-b)**m,c)
                    elif m==-1:
                        for l,f in bottom1(swap,i).items():acc(f,-coef/poles[l],c)
                    for k,ii,j,q in MAT:
                        if ii!=i or k==6:continue
                        l=KEYS[swap][k]
                        if l is None:continue
                        for dest,r in shifted(a,m,l).items():
                            R[j][dest]-=q*coef*r
    ans={w:sum(f.as_expr()*c for c,f in d.items() if f) for w,d in totals.items()}
    return {w:q for w,q in ans.items() if q}

def run(names):
    start=time.perf_counter()
    data={}
    out=ROOT/'results'/'amplitude_qqg_contact.json'
    if out.is_file():data=json.loads(out.read_text())
    for name in names:
        B=calc(name)
        print(name,'inner basis',len(B),'letters',set(a for w in B for a in w),time.perf_counter()-start,flush=True)
        (ROOT/f'data/amplitude_qqg_{name}_hpl.json').write_text(json.dumps([[w,str(q)] for w,q in B.items()],indent=1))
        expr=outer(B)
        print(name,expr,time.perf_counter()-start,flush=True)
        val=numerical(expr,dps=46) if expr.free_symbols else expr.evalf(38)
        print('numeric',val,flush=True)
        if name=='inclusive':
            ref=-s.Rational(15,4)-2*s.pi**2/9+s.pi**4/360+25*s.zeta(5)/3+Z3/6-s.pi**2*Z3/3
            assert s.expand(expr-ref)==0,s.expand(expr-ref)
        bench=json.loads((ROOT/'results'/'amplitude_qqg_dalitz.json').read_text())['samples'][-1]
        raw=bench[dict(inclusive='inclusive',self='delta0',zz='z(1-z)')[name]]
        assert abs(val-s.Rational(raw))<1e-7
        data[name]=dict(expression=str(expr),decimal=str(val),difference_to_dalitz42=str((val-s.Rational(raw)).evalf(8)))
        out.write_text(json.dumps(data,indent=2)+'\n')
def ns_run():
    start=time.perf_counter()
    out=ROOT/'results'/'amplitude_qqg_ns_weight.json'
    data={}
    colored=0
    for ch,f in zip('ABCDEF',[9,1,s.Rational(1,9),15,s.Rational(5,3),25]):
        B=calc('zz',ch)
        print(ch,'inner basis',len(B),'letters',set(a for w in B for a in w),time.perf_counter()-start,flush=True)
        (ROOT/f'data/amplitude_qqg_{ch}_hpl.json').write_text(json.dumps([[w,str(q)] for w,q in B.items()],indent=1))
        expr=outer(B)
        val=numerical(expr,dps=48) if expr.free_symbols else expr.evalf(40)
        print(ch,'numeric',val,time.perf_counter()-start,flush=True)
        data[ch]=dict(expression=str(expr),decimal=str(val))
        colored+=val*f*s.Rational(8,3)
        out.write_text(json.dumps(data,indent=2)+'\n')
    data['colored_3_5']=str(colored)
    print('colored',colored,flush=True)
    out.write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    import sys
    if 'NS' in sys.argv:ns_run()
    else:run(sys.argv[1:] or ['inclusive','self','zz'])
