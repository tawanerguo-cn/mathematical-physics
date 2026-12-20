"""Single 023 mass, with possible poles 02,13,23. Any angular numerator.
Input data convention is that of v20cyclecut.reduce_case.
"""
from v20last import close
from v20treecalc import *
from flint import fmpq_series as Rat
from v20jetdbl_stage import gamma_ratio
from v20jetdbl_run import multiply
from itertools import product
from math import factorial,comb,prod
from functools import lru_cache
N=6
ctx.cap=max(ctx.cap,12)
def nil():return Rat([],prec=N+1)
one=Rat([1],prec=N+1)
b=Rat([0,1],prec=N+1)
masks=(1,2,4,8,5,9,12,13,10,15)

def powers(*L):return tuple(sum(w for t,w in L if t==k)for k in masks)
unit=powers()
def shift(U,j):return tuple(x*j for x in U)
def clean(D):return {k:v for k,v in D.items()if v.coeffs()}

@lru_cache(None)
def poch(a,k):
    # rf(1+a*b,k), after stripping b^valuation
    if k>=0:return 0,prod((i+b*a for i in range(1,k+1)),start=one)
    return -1,one/(prod((-i+b*a for i in range(1,-k)),start=one)*a)
@lru_cache(None)
def gam(top,bot,extra=1):
    v=extra;c=one
    for inputs,sig in ((top,1),(bot,-1)):
        for a,k in inputs:
            j,f=poch(a,k)
            v+=j*sig
            c=c*f if sig==1 else c/f
    assert v>=0
    return c*b**v

@lru_cache(None)
def outer(P,l):
    if l<=0:return nil()
    return gam(((2,P),(1,-l),(-2,l-P-2)),((-1,-1-P),(3,1+P-l)))/factorial(l-1)

@lru_cache(None)
def angle_power(e):
    # Average the e-th power of d12 about v. Variables Z=w^2, Y=|w-vhat|^2, V=v^2, B=d13.
    from flint import fmpq_mpoly_ctx
    C=fmpq_mpoly_ctx.get(('Z','Y','V','B'))
    Z,Y,V,B=C.gens();L=1+Z-Y;K=1+V-B
    m=1+Z*V-L*K/2;v=(4*Z-L**2)*(4*V-K**2)/4
    out=defaultdict(nil)
    z=one
    for i in range(e//2+1):
        if i:z=z*Q(2*i-1)/(2*i-1+2*b)
        for t,d in (m**(e-2*i)*v**i).terms():
            out[tuple(map(int,t))]+=z*comb(e,i*2)*d
    return clean(out)

def push(out,W,ex=unit,f=1):
    for (k,e),v in W.items():out[k,plus(e,ex)]+=v*f

def axes(sw):
    # D=C+pZ+qY, B=p+q, A=C+q, M=A-q^2/B
    x,s=(8,1)if sw else(1,8)
    C=powers((x,1),(s,1))
    p=powers((x,1),(4,1))
    q=powers((s,1),(4,1))
    B=powers((4,1),(9,1))
    A=powers((s,1),(x+4,1))
    M=powers((x,1),(s,1),(13,1),(9,-1))
    return C,p,q,B,A,M

@lru_cache(None)
def scalar(k,a,sw):
    assert k>0
    C,p,q,B,A,M=axes(sw)
    V=defaultdict(nil)
    if a>=0:
        # Translate by q/B. The squared radial Gaussian tadpole exponent is j+i.
        for i in range(a//2+1):
            for j in range(a-2*i+1):
                u=i+j
                z=gam(((1,u),(-1,k-2-u)),((1,i),))
                z*=Q(factorial(a),factorial(i)*factorial(j)*factorial(a-j-2*i)*factorial(k-1))
                e=plus(plus(shift(q,2*(a-u)),shift(B,-1-u-2*(a-u))),shift(M,u+1-k))
                V[0,e]+=z
    elif k>1:
        push(V,scalar(k-1,a,sw),shift(A,-1),1-2*(1+b+a)/(k-1))
        push(V,scalar(k,a+1,sw),plus(B,shift(A,-1)))
    elif a==-1:
        V[1+int(sw),shift(A,-1)]+=one
    else:
        d=a+1
        push(V,scalar(1,d,sw),plus(B,shift(A,-1)),(d+2*b)/d)
        push(V,scalar(2,d,sw),plus(plus(B,M),shift(A,-1)),Q(2,d))
    return clean(V)

@lru_cache(None)
def split2(k,a,m):
    if k<=0:
        if a>=0 or m>=0:return {}
        assert k==0
        p=gam(((1,a),(1,m),(-1,-a-m-2)),((2,1+a+m),))
        return {(3,unit):p/(factorial(-a-1)*factorial(-m-1))}
    if not m:return scalar(k,a,False)
    if not a:return scalar(k,m,True)
    C,p,q,*_=axes(False);V=defaultdict(nil)
    if a<0 and m<0:
        push(V,split2(k-1,a,m),shift(C,-1))
        push(V,split2(k,a+1,m),plus(p,shift(C,-1)),-1)
        push(V,split2(k,a,m+1),plus(q,shift(C,-1)),-1)
    elif m>0:
        push(V,split2(k-1,a,m-1),shift(q,-1))
        push(V,split2(k,a,m-1),plus(C,shift(q,-1)),-1)
        push(V,split2(k,a+1,m-1),plus(p,shift(q,-1)),-1)
    else:
        push(V,split2(k-1,a-1,m),shift(p,-1))
        push(V,split2(k,a-1,m),plus(C,shift(p,-1)),-1)
        push(V,split2(k,a-1,m+1),plus(q,shift(p,-1)),-1)
    return clean(V)

@lru_cache(None)
def angular(k,D):
    a,f,e,g,m=D
    assert e>=0
    out=defaultdict(nil)
    for (u,v,i,j),z in angle_power(e).items():
        if g+j>=0:continue
        c=outer(1+a+f+m-k+i,-g-j)*z
        push(out,split2(k,a+u,m+v),unit,c)
    return clean(out)
def maskpoly(m):
    return sum(t for j,t in enumerate(ring().gens()[:4])if m>>j&1)

@lru_cache(None)
def layers(order=(1,0,2)):
    Z=mzv(N);I=eye(4)
    D={fkey(maskpoly(m)):zero(4)for m in masks}
    for m in [1,2,4,8,15]:add(D,maskpoly(m),I,2 if m!=15 else -8)
    def block(i,j,t):
        M=zero(4);M[i,j]=1
        for m,a in t:add(D,maskpoly(m),M,a)
    block(0,0,[(1,1),(8,1),(13,1),(4,-1),(9,-2)])
    block(1,1,[(5,2),(4,-2)])
    block(2,2,[(12,2),(4,-2)])
    block(1,0,[(8,1),(4,1),(1,-1),(13,-1)])
    block(2,0,[(1,1),(4,1),(8,-1),(13,-1)])
    P=Z.base
    data=[Q(0)]*Z.r
    for v in gamma_ratio((1,1),(2,),N):
        for t in sy.Add.make_args(sy.expand(v)):
            if t:
                c,g=t.as_coeff_Mul();data[Z.basis.index(g)]+=Q(str(c))
    C=Mat([data])
    # T_Z tends to 1 iff x is the first of (x,r,s) to vanish.
    left=next(k for k in order if k!=1)
    V=join(P,C*2-P if left==0 else P,C*2-P if left==3 else P,C)
    tab=[]
    for k,j in enumerate(order):
        L=Stage(D,order[k:])
        if k<2:
            D,V=L.advance(V,Z)
        else:
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
        tab.append(L)
    return tab,V,Z

def input_table(rows,tab):
    # rows indexed by ((13,)*k,p,J), including k=0.
    K=Set(tab[0].D);indexes=[K.lookup[fkey(maskpoly(m))]for m in masks]
    T=defaultdict(nil)
    for (I,p,J),L in rows.items():
        if 15 in I:continue
        k=len(I);assert all(t==13 for t in I)
        for j,X,D,c,idx in L:
            assert sum(X)==-5+2*k+len(J)
            h=powers((1,2+X[0]),(2,2+X[1]),(4,1+X[2]),(8,1+X[3]),(15,-5),*((m,-1)for m in J))
            push(T,angular(k,tuple(D)),h,b**j*c)
    V={}
    for (i,ex),v in clean(T).items():
        h=[0]*K.n
        for a,j in zip(ex,indexes):h[j]+=a
        key=tuple(h)
        if key not in V:V[key]=Mat(N+1,4)
        for j,c in enumerate(v.coeffs()):V[key][j,i]+=c
    return V

def evaluate(rows,order=(1,0,2),show=False):
    tab,C,Z=layers(order)
    A=input_table(rows,tab)
    for i,L in enumerate(tab):
        if show:print(L.j,L.n,L.s,L.r0,L.r1,L.flags,len(A),flush=True)
        if not A:return [sy.S.Zero]*(N+1)
        A=forward(A,L)
    H=sum(A.values(),zero(N+1,tab[-1].dim))
    V=close(tab[-1],C,Z,H)
    norm=multiply(gamma_ratio((2,-2),(3,),N),[8*(-1)**j for j in range(N+1)])
    return multiply(V,norm)

def entries(key,c,order=(1,0,2),show=False):
    from v20cyclecut import reduce_case
    rows={k:v for k,v in reduce_case(key,c).items()if 15 not in k[0]}
    out=evaluate(rows,order,show)
    return dict(key=key,color=c,order=order,count=sum(map(len,rows.values())),
                b={str(i-5):str(x)for i,x in enumerate(out)if x})
def main():
    from v20cyclecut import keys
    priority=[(0,4),(2,4)]
    T=[]
    for j,c in priority+[(k,c)for k in range(len(keys))for c in range(5)if (k,c)not in priority]:
        key=keys[j]
        if not cases(c).get(key):continue
        a=entries(key,c)
        d=entries(key,c,(1,2,0))
        assert a['b']==d['b'],(j,c,a,d)
        a.update(index=j,id=cases(c)[key][0][-1],checked=d['order'])
        print(j,c,a['count'],a['b'].get('-4'),flush=True)
        T.append(a)
    (results/'v20jetdbl_leaf.json').write_text(json.dumps(T,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()
