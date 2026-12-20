"""Exact reduction of the mixed detectors to a finite GPL matrix product.
Uses python-flint 0.9.0. Derivation and notation in derivations/mixed.md.
No input from the tabulated EEC, endpoints or numerical fits.
"""
from flint import fmpq_mpoly_ctx
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import json, time
from endpoints_ps import rational
ctx=fmpq_mpoly_ctx.get(['a','w','p'])
O=ctx.constant(0)
ONE=ctx.constant(1)
class Fr:
    __slots__=('n','d')
    def __init__(self,n=0,d=1):
        n=O+n; d=O+d
        if not d:raise ZeroDivisionError
        if not n:self.n,self.d=O,ONE;return
        if not d.is_constant():
            c=n.gcd(d)
            if not c.is_one():n=n//c;d=d//c
        f=d.leading_coefficient()
        self.n,self.d=n/f,d/f
    def __bool__(self):return bool(self.n)
    def __neg__(self):return Fr(-self.n,self.d)
    def __add__(self,x):
        if not x:return self
        if not isinstance(x,Fr):return Fr(self.n+x*self.d,self.d)
        if not self:return x
        if self.d==x.d:return Fr(self.n+x.n,self.d)
        return Fr(self.n*x.d+self.d*x.n,self.d*x.d)
    __radd__=__add__
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        if not isinstance(x,Fr):return Fr(self.n*x,self.d)
        if not x or not self:return ZERO
        return Fr(self.n*x.n,self.d*x.d)
    __rmul__=__mul__
    def __truediv__(self,x):
        if not isinstance(x,Fr):return Fr(self.n,self.d*x)
        return Fr(self.n*x.d,self.d*x.n)
    def __rtruediv__(self,x):return Fr(self.d*x,self.n)
    def __pow__(self,n):return Fr(self.n**n,self.d**n) if n>=0 else Fr(self.d**(-n),self.n**(-n))
    def __repr__(self):return '(%s)/(%s)'%(self.n,self.d)
    def diff(self,i):return Fr(self.n.derivative(i)*self.d-self.n*self.d.derivative(i),self.d**2)
    def at(self,i,x):
        return peval(self.n,i,x)/peval(self.d,i,x)
def group(poly,i):
    out=defaultdict(dict)
    for k,n in poly.to_dict().items():
        out[k[i]][k[:i]+(0,)+k[i+1:]]=n
    return {k:ctx.from_dict(v) for k,v in out.items()}
def peval(poly,i,x):
    g=group(poly,i)
    if not x:return Fr(g.get(0,0))
    if not g:return ZERO
    d=max(g)
    return Fr(sum(n*x.n**k*x.d**(d-k) for k,n in g.items()),x.d**d)

ZERO=Fr()
one=Fr(1)
a,w,p=map(Fr,ctx.gens())
z=1/(1-p*p)
f=(1-w)/(1-z*w)
rho=z*w*f
V=1-rho
A=1-a*w
L=1-a*z*w
poles=((ZERO,one,1/w,1/(z*w),1/rho),(ZERO,one,1/z,1+p,1-p))

def split(r,i):
    """Principal parts and polynomial by Taylor division in the rational field."""
    if not r:return {}
    var=(a,w)[i]
    out={}
    num,den=r.n,r.d
    for j,q in enumerate(poles[i]):
        line=(var-q).n
        d=den
        m=0
        while d.degrees()[i]>0:
            t,rem=divmod(d,line)
            if rem:break
            d=t;m+=1
        if not m:continue
        scale=line.derivative(i)
        def jet(poly):
            g=group(poly,i)
            from math import comb
            return [sum((Fr(v*comb(k,l))*q**(k-l) for k,v in g.items() if k>=l),ZERO) for l in range(m)]
        ns,ds=jet(num),jet(d*scale**m)
        coeff=[]
        for k in range(m):
            val=(ns[k]-sum(ds[k-h]*coeff[h] for h in range(k)))/ds[0]
            coeff.append(val)
            if val:out[j,k-m]=val
    # Long division at infinity
    g,h=group(num,i),group(den,i)
    g={k:Fr(v) for k,v in g.items()}
    m=max(h)
    for k in range(max(g)-m,-1,-1):
        c=g.get(k+m,ZERO)/Fr(h[m])
        if not c:continue
        out[0,k]=c
        for j,t in h.items():
            if j<m:g[k+j]=g.get(k+j,ZERO)-c*Fr(t)
    check=r-sum(coef*(var-poles[i][j])**k for (j,k),coef in out.items())
    assert not check,('unknown pole',i,check)
    return out

# Basis 1, C, R, g, pairwise products, Li2(X), Li2(Y), F(X,Y).
words=['','c','r','g']+[''.join(x) for x in combinations_with_replacement('crg',2)]+['X','Y','F']
def key(x):return ''.join(sorted(x,key='crg'.index))
def edges(m):
    if m=='X':return [('r','X',-1)]
    if m=='Y':return [('r','Y',-1),('c','Y',1)]
    if m=='F':return [('r','r',-1),('c','r',1),('r','X',1),('c','Z',-1),('r','Y',-1),('c','Y',1)]
    return [(m[:i]+m[i+1:],q,1) for i,q in enumerate(m)]

# factorization modulo nonzero w-independent constants
logs={'c':(w,{2:1,3:-1}),'r':(rho,{}),'g':(w*f,{0:1,3:1}),
      'X':(V,{}),'Y':(1/(1-z*w),{1:1,2:-1}),'Z':((1-w)*rho/w,{4:1,2:-1})}

# dF/dw or dF/da matrices
@lru_cache(None)
def pure():
    alpha=poles[0]
    names=[(i,k) for i in range(-2,5) for k in words]  # -2 and -1 denote E0,E1
    deriv=defaultdict(Fr)
    def inc(i,m,j,n,pref,c=1):
        if pref:deriv[(i,m),(j,n)]+=c*pref.diff(1)/pref
    for i,m in names:
        if i>=0:
            inc(i,m,-1,m,1-alpha[i])
            inc(i,m,-2,m,alpha[i],-1)
        for n,q,c in edges(m):
            scale,parts=logs[q]
            inc(i,m,i,n,scale,c)
            for j,power in parts.items():
                if i<0:
                    inc(i,m,i,n,(i+2)-alpha[j],c*power)
                elif i!=j:
                    inc(i,m,i,n,alpha[i]-alpha[j],c*power)
                    inc(i,m,j,n,alpha[i]-alpha[j],-c*power)
    out=[]
    for (im,jn),v in deriv.items():
        if not v:continue
        for (idx,k),cf in split(v,1).items():
            assert k==-1 and cf.n.is_constant() and cf.d.is_one()
            order=int(cf.n.leading_coefficient())
            assert not cf-order
            out.append((names.index(im),names.index(jn),idx,order))
    return names,out


def firststage(kind):
    # Generating function after the exact angular reduction.
    U=a*z*w*A/L
    r=a*f*L/A
    J=3*a**4*w*w*f*V/(2*(1-z*w)*L)
    C,B,D=rational(A,U,r,a*(1+rho),a*a*V**2)
    p0,p1,p2=[J*q/U for q in C]
    q0,q1=[J*q/(a*V) for q in B]
    d0,d1,d2=[J*q for q in D]
    h=defaultdict(Fr)
    if kind==0:h['']=p0+d0
    if kind==1:
        h.update({'':p1+d1,'c':2*p0,'r':-p0-q0,'g':p0+d0})
    if kind==2:
        h.update({'':p2+d2,'c':2*p1,'r':-p1-q1,'g':p1+d1,
             'cc':p0,'cr':-p0-q0,'rr':(p0+q0)/2,'cg':2*p0,'rg':-p0-q0,'gg':(p0+d0)/2,
             'X':p0-q0,'Y':-2*p0,'F':p0+q0})
    # Hermite reduction including all lower-weight terms.
    out=defaultdict(Fr)
    for m in reversed(words):
        if not h[m]:continue
        primitive=ZERO
        for (j,k),c in split(h[m],0).items():
            if k==-1:out[j,m]+=c
            else:primitive+=c*(a-poles[0][j])**(k+1)/(k+1)
        if primitive:
            out[-1,m]+=primitive.at(0,one)
            out[-2,m]-=primitive.at(0,ZERO)
            for n,q,c in edges(m):
                co=sum(s/(a-poles[0][j]) for j,s in logs[q][1].items())
                h[n]-=primitive*c*co
    return {k:v for k,v in out.items() if v}

def encode(x):
    def flatten(t):
        assert t.degrees()[0]<=0 and t.degrees()[1]<=0
        return [[i[2],int(c.numerator),int(c.denominator)] for i,c in t.to_dict().items()]
    return [flatten(x.n),flatten(x.d)]


def generate(kind):
    names,mat=pure()
    h=firststage(kind)
    print('a-reduction',kind,len(h),flush=True)
    wt=lambda pair: (2 if pair[1] in ['X','Y','F'] else len(pair[1]))+int(pair[0]>=0)
    Q=[];P=[]
    for i in sorted(range(len(names)),key=lambda i:-wt(names[i])):
        if not h.get(names[i]):continue
        prim=ZERO
        for (j,k),c in split(h[names[i]],1).items():
            if k==-1:Q.append([i,j,encode(c)])
            else:
                P.append([i,j,k+1,encode(c/(k+1))])
                prim+=c*(w-poles[1][j])**(k+1)/(k+1)
        if prim:
            for ii,j,l,o in mat:
                if i==ii:
                    assert wt(names[i])>wt(names[j])
                    h[names[j]]=h.get(names[j],ZERO)-o*prim/(w-poles[1][l])
    print('w-reduction',kind,len(P),len(Q),flush=True)
    return {'P':P,'Q':Q}

if __name__=='__main__':
    start=time.time()
    names,mat=pure()
    print('pure basis',len(names),len(mat))
    results={'basis':names,'connection':mat}
    for i in range(3):
        results[str(i)]=generate(i)
        print('elapsed',time.time()-start)
    file=Path(__file__).resolve().parents[1]/'results'/'ps_gpl.json'
    file.write_text(json.dumps(results,default=int,separators=(',',':')))
