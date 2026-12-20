"""Exact radial GPL primitive at arbitrary z for the singlet qqgg gg cut."""
from si3scalar import Q,x,z,ROOT,R,fmpq
from functools import lru_cache
from fractions import Fraction as F
from si3const import shuf
import json,time,sys
p=x
q=(1-p)/(1-z*p)
m=z*p*q
# 0 means r; other letters mark factors 1-u r
u=[0,Q(1),m,p,q,z*p,z*q]
c=[Q(0)]+[1/a for a in u[1:]]
def iszero(f):return f.p.is_zero() if isinstance(f,Q) else f==0
def add(*args):
    out={}
    for d in args:
        for k,v in d.items():out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if not iszero(v)}
def scale(g,h):
    if iszero(g):return {}
    return {w:g*v for w,v in h.items()}
def G(w=(),s=''):return {(w,s):1}
def mul(f,g):
    return add(*({(k,''.join(sorted(l+b))):int(q)*r*s for k,q in shuf(i,j).items()}
                 for (i,l),r in f.items() for (j,b),s in g.items()))
def letter(i):return G((i,))
def ell(s):return G((),s)
def pref(t,h):return {((t,)+w,s):v for (w,s),v in h.items()}
def neg(h):return scale(-1,h)
def sub(f,g):return add(f,neg(g))
def pure():
    lp,lq,lm,lc=map(ell,'pqmc')
    lv=add(letter(1),letter(2))
    lt=letter(4);lu=letter(3);ls=add(lm,scale(2,letter(0)))
    # -Li2(1-X), all X(0)=1
    def bx(lnX,*ids):
        return add(*(scale(-1 if a<0 else 1,pref(abs(a),lnX)) for a in ids))
    VT=bx(sub(lv,lt),0,6,-4);VU=bx(sub(lv,lu),0,5,-3)
    T=bx(neg(lt),0,-4);U=bx(neg(lu),0,-3)
    VTU=bx(add(lv,neg(lt),neg(lu)),0,0,-4,-3)
    half=F(1,2)
    def square(h):return scale(-half,mul(h,h))
    Be=add(VT,VU,T,U,neg(VTU),square(sub(lt,lu)))
    Bt=add(VT,T,mul(ls,sub(lt,scale(half,lv))),square(lt))
    Bu=add(VU,U,mul(ls,sub(lu,scale(half,lv))),square(lu))
    I=neg(add(scale(2,sub(G((1,0)),G((2,0)))),mul(lm,sub(letter(1),letter(2)))))
    D1=add(letter(5),letter(6),neg(lc))
    D2=add(lp,letter(6),neg(lt),scale(-half,lm))
    D3=add(lq,letter(5),neg(lu),scale(-half,lm))
    return [G(),lv,ls,lt,lu,Be,Bt,Bu,I],[G(),D1,D2,D3,neg(lm)]
@lru_cache(None)
def split(n,ids):
    # partial fractions r^n/prod(1-u_i r), output r^n or (r-c_i)^-d
    if not ids:return {(0,n):Q(1)}
    a,b=ids[0],ids[-1]
    if a!=b:
        d=u[a]-u[b]
        return add(scale(u[a]/d,split(n,ids[:-1])),scale(-u[b]/d,split(n,ids[1:])))
    if n==0:
        assert len(ids)<=2
        return {(a,-len(ids)):(-c[a])**len(ids)}
    return scale(c[a],sub(split(n-1,ids),split(n-1,ids[1:])))
def rational(i,j,row):
    num,den=row
    d=dict(den)
    n1=d.pop('x',0);n2=d.pop('y',0)
    h=d.pop('x^2 - 4*x*y*z + 2*x*y + y^2',0)
    ell=(i==8)+(j==4)
    norm=((p*q)**2*(1-m)/(1-z*p)/(p**n1*q**n2*(1-m)**(2*h+ell)))
    norm/=z**d.pop('z',0)*(z-1)**d.pop('z - 1',0)
    n5=d.pop('x*z - 1',0);n6=d.pop('y*z - 1',0)
    norm*=(-1)**(n5+n6)
    ids=(1,2)*d.pop('x*y*z - x - y + 1',0)+(5,)*n5+(6,)*n6
    assert not d
    co={}
    for a,b,f,g,k in num:
        n=f+g+5-n1-n2-2*h-ell
        assert n>=0
        co[n]=co.get(n,Q(0))+fmpq(a,b)*(p**f*q**g*z**k)
    parts=add(*(scale(v,split(n,ids)) for n,v in co.items()))
    return scale(norm,parts)
@lru_cache(None)
def reg(w):
    if not w:return {():1}
    if max(w)==0 or min(w)==max(w)==1:return {}
    if w[0]!=1 and w[-1]!=0:return {w:1}
    k=1 if w[0]==1 else 0
    d=shuf((k,),w[1:] if k else w[:-1])
    return add(*(scale(-q/d[w],reg(v)) for v,q in d.items() if v!=w))
def rat(g):
    if isinstance(g,Q):return g
    return Q(fmpq(int(g.numerator),int(g.denominator)))
@lru_cache(None)
def val(w):return {v:rat(q) for v,q in reg(w).items()}
@lru_cache(None)
def primitive(i,n,w):
    if n==-1:return val((i,)+w)
    if i==0:
        assert n>=0
        if not w:return {():Q(1)/(n+1)}
        a=w[0]
        return scale(Q(1)/(n+1),sub(scale(1-c[a]**(n+1),val(w)),
               add(*(scale(c[a]**(n-j),primitive(0,j,w[1:])) for j in range(n+1)))))
    assert n==-2 and i in [5,6]
    h=scale(-1/(1-c[i]),val(w))
    if not w:return add(h,{():-1/c[i]})
    a=w[0]
    if a==i:return add(h,primitive(i,-2,w[1:]))
    return add(h,scale(1/(c[i]-c[a]),sub(val((i,)+w[1:]),val(w))))
def serial(g):
    def t(h):
        return [[int(d.numerator),int(d.denominator),int(i[0]),int(i[2])] for i,d in h.terms()]
    return [t(g.p),t(g.q)]
def compute():
    start=time.time()
    M=json.loads((ROOT/'results/si3matrix.json').read_text())['matrix']
    V,D=pure()
    parts={};out={}
    for ij,row in M.items():
        i,j=map(int,ij.split(','))
        coeff=rational(i,j,row)
        purepart=mul(V[i],D[j])
        for (k,n),val0 in coeff.items():
            for (w,s),fac in purepart.items():
                key=(k,n,w,s)
                parts[key]=parts.get(key,0)+val0*rat(fac)
        print('partial',ij,len(coeff),len(parts),time.time()-start,flush=True)
    for count,((k,n,w,s),v) in enumerate(parts.items()):
        if iszero(v):continue
        for r,fac in primitive(k,n,w).items():
            key=(r,s)
            out[key]=out.get(key,0)+v*fac
        if count%100==0:print('primitive',count,len(out),time.time()-start,flush=True)
    data=[(w,s,serial(v)) for (w,s),v in sorted(out.items()) if not iszero(v)]
    return dict(words=data,arguments=['0','1','1/m','1/p','1/q','1/(zp)','1/(zq)'],
        logs={'p':'log p','q':'log q','m':'log m','c':'log(1-z)'},terms=len(data),
        normalization='full r-integral folded to 0<p<1/(1+sqrt(1-z)), including Jacobian')
if __name__=='__main__':
    d=compute()
    print('terms',d['terms'])
    (ROOT/'results/si3radial.json').write_text(json.dumps(d,separators=(',',':'))+'\n')
