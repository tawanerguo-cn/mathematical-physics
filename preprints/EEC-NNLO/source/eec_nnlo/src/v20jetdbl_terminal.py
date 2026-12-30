"""Terminal signed alphabet reduction to exact alternating Euler sums."""
from v20jetdbl_contract import read
from v20jetdbl_sboundary import O,Ring,imag
from v20jetind_exact import periods,symbols,decode
from v20jetdbl_lower import dump
from flint import fmpq as Q
from functools import lru_cache
from math import factorial,comb
from collections import defaultdict,Counter
import sympy as sy
letters=0,1,-1
N=6
u=Ring.gen(0)
unit=Ring.constant(1)
@lru_cache(None)
def G(w):
    return imag(periods6(tuple(letters[i]for i in w)))
@lru_cache(None)
def crossed(w):
    t=O
    for i in range(len(w)+1):
        t+=(-u)**i*G(w[i:])/Q(factorial(i))
        if i==len(w) or w[i]!=1:break
    return t
@lru_cache(None)
def reflect(w):
    if not w:return {():Q(1)}
    i=w[0]
    V={}
    for v,t in reflect(w[1:]).items():
        V[(0,)+v]=-t
        if i:V[(i,)+v]=t
    return V
@lru_cache(None)
def end(w):
    # q goes from 0 to infinity above the positive real axis.
    return sum((sum((G(a)*t for a,t in reflect(w[:i][::-1]).items()),O)*
                crossed(w[i:])*(-1)**i for i in range(len(w)+1)),O)

@lru_cache(None)
def jet(w,right,n):
    # expansion of G_w(q) or G_w(1/q) near q=0 in the local coordinate.
    if not w:return (unit if n==0 else O,)+(O,)*N
    j=w[0];t=w[1:];v=[O]*(N+1)
    if j==0 or right:
        for k,a in enumerate(jet(t,right,n)):v[k]+=a*(-1 if right else 1)
    if j:
        for ell in range(n):
            g=-1 if j==1 else (-1)**(n-ell-1)
            for k,a in enumerate(jet(t,right,ell)):v[k]+=a*g
    z=[O]*(N+1)
    if n==0:
        z[0]=end(w)if right else O
        for k in range(1,N+1):z[k]=v[k-1]/Q(k)
    else:
        for k in reversed(range(N+1)):z[k]=(v[k]-(z[k+1]*(k+1)if k<N else O))/Q(n)
    return tuple(z)

@lru_cache(None)
def apart(T):
    a=[i for i,n in enumerate(T)if n<0];p=[i for i,n in enumerate(T)if n>0]
    if len(a)+len(p)<=1:
        j=(a+p+[0])[0]
        return {(j,T[j]):Q(1)}
    A=defaultdict(Q)
    def add(t,c):
        for k,v in apart(tuple(t)).items():A[k]+=c*v
    t=list(T)
    if len(a)>=2:
        i,j=a[:2]
        c=Q(1,letters[i]-letters[j])
        t[j]+=1;add(t,c)
        t[j]-=1;t[i]+=1;add(t,-c)
    else:
        i=p[0];j=a[0]if a else p[1]
        t[i]-=1;add(t,letters[j]-letters[i])
        t[j]+=1;add(t,Q(1))
    return {k:v for k,v in A.items()if v}

@lru_cache(None)
def integ(i,n,w):
    if n==-1:return end((i,)+w)
    m=n+1
    if m>0:
        v=sum((jet(w,True,j)[0]*Q(comb(m,j)*(-letters[i])**(m-j))for j in range(m+1)),O)
        if i:v-=jet(w,False,0)[0]*Q((-letters[i])**m)
    elif i==0:v=-jet(w,False,-m)[0]
    else:v=-jet(w,False,0)[0]*Q(-letters[i])**m
    if w:
        h=[0]*3;h[i]=m;h[w[0]]-=1
        for (j,k),c in apart(tuple(h)).items():v-=integ(j,k,w[1:])*c
    return v/Q(m)

def expr(v):return sy.expand(decode(v).xreplace({sy.pi:sy.I*sy.pi}))
def run():
    global periods6
    periods6=periods(N)
    V=defaultdict(lambda:O)
    for k,w,mon,row in read('words'):
        assert set(w)<={0,1,2}
        u0=Ring.from_dict({tuple(mon):1})
        for j,n,d in row:
            for (i,t),f in apart((j-5,-1,-2)).items():
                V[k,tuple(w),i,t]+=u0*f*Q(n,d)
    print('building',len(V),flush=True)
    R=defaultdict(lambda:O);bounds=defaultdict(lambda:O)
    for (k,w,i,t),val in V.items():
        if not val:continue
        if t>=0:
            for r in range(t+1):
                for n in range(r+2):
                    for j,h in enumerate(jet(w,True,n)):
                        bounds[k,1,n-r-2,j]+=val*Q(comb(t,r)*(-letters[i])**(t-r))*h
        else:
            if not i:
                for n in range(-t):
                    for j,h in enumerate(jet(w,False,n)):bounds[k,0,n+t,j]+=val*h
            if t==-1:
                for j,h in enumerate(jet(w,True,0)):bounds[k,1,-1,j]+=val*h
        R[k]+=val*integ(i,t,w)
    bad={k:str(expr(v))for k,v in bounds.items()if v}
    print('endpoints',len(bad),list(bad.items())[:5],flush=True)
    assert not bad
    from v20jetdbl_stage import gamma_ratio
    from v20jetdbl_run import multiply
    # 16 e^(-3 gamma b) Gamma(3-2b)/((1+b)Gamma(1+b)(3+8b))
    b=sy.Symbol('b')
    pref=gamma_ratio((-2,),(1,),3)
    pref=multiply(pref,[sy.series(16*(2-2*b)*(1-2*b)/((1+b)*(3+8*b)),b,0,4).removeO().coeff(b,j)for j in range(4)])
    raw=[sy.expand(sy.re(expr(R[k])))for k in range(3,7)]
    full=multiply(raw,pref)
    assert not any(x.free_symbols for x in full)
    print('real',full,flush=True)
    print('numeric',[v.evalf(30)for v in full],flush=True)
    dump('terminal',dict(powers=[-2,-1,0,1],real=list(map(str,full)),numeric=[str(v.evalf(45))for v in full],
                         oriented_raw=[str(expr(R[k]))for k in range(3,7)],failed_endpoint_checks=bad))
if __name__=='__main__':run()
