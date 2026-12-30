"""Two detector triples with total mass and at most one open angular pole."""
from v20rfdbl import *
from v20jetdbl import mix,one,zero,b,rf,J as baseJ,cap
from v20jetdbl_stage import gamma_ratio,factors,layers
from v20jetdbl_run import multiply
from v20rayform import Set,fkey,Mat,coefficients
from v20raypush import forward
from v20rfdbl_compact import compact
from v20mzv import MZV
from math import comb

@lru_cache(None)
def gamma(i,a):
    """Valuation and regular part of Gamma(i+a b)/Gamma(1+a b)."""
    if i>0:return 0,rf(1+a*b,i-1)
    return -1,one/rf(1-a*b,-i)*Q((-1)**(-i),a)

@lru_cache(None)
def mass(i,j):
    """B(i+4b,j-i+4b)/B(4b,4b), for any two integers i,j."""
    a,A=gamma(i,4);c,C=gamma(j-i,4);e,E=gamma(j,8)
    k=1+a+c-e
    assert k>=0
    return 2*b**k*A*C/E

@lru_cache(None)
def cauchy(i,j):
    """Exponents p^(i+3b)/(1+p)^(j+8b) multiplying dmu and the angular pole."""
    if j>=i>=-1 and j>=0:return baseJ(i+1,j)
    out=defaultdict(zero)
    def add(src,c,x=0,l=0):
        for (v,m,n),w in src.items():out[v,m+x,n+l]+=c*w
    if j<0:
        for r in range(-j+1):add(cauchy(i+r,0),comb(-j,r))
    elif j>0:
        if i>0:
            add(cauchy(i-1,j-1),1)
            add(cauchy(i-1,j),-1)
        else:
            assert i<-1
            add(cauchy(i,j-1),1)
            add(cauchy(i+1,j),-1)
    elif i>0:
        d=3*b-i
        # (3b-i) J_i=8b(1+Q)J_{i,1}-(i+3b)Q J_{i-1}-b M_i.
        for u in [0,1]:add(cauchy(i,1),8*b/d,u)
        add(cauchy(i-1,0),-(i+3*b)/d,1)
        out[0,0,0]-=b*mass(i,0)/d
    else:
        # Invert both vectors: J_{i,j}(Q) = J_{j-i-1,j}(1/Q)/Q.
        assert i<-1
        for (v,m,n),w in cauchy(-i-1,0).items():
            out[(0,2,1)[v],-m-n-1,n]+=w
    return {k:v for k,v in out.items()if v.coeffs()}

def project(N,col,original=None):
    sub=defaultdict(lambda:defaultdict(list))
    for k,I,J,c,j,X,D,a in rows(N,'dbl',original,col):
        sub[degree(I,J,X)][I.count(15),J].append((c,j,X,D,int(a.p),int(a.q)))
    result=defaultdict(zero)
    for hom,T in sub.items():
        Y,count=mix(T,(col,))
        assert all(yes for k,j,c,yes in count)
        for (K,E,A,B,pole),w in Y.items():
            fc=cauchy(A-1,B)if pole else {(0,0,0):mass(A,B)}
            r,s,a,c,u,v,m,n,q=E
            for (i,p,l),z in fc.items():
                ex=(r,s,a,c+1-m-n,u,v-m-n,m,n,q+p,l,-5+hom,-1)
                result[ex,i]+=w*z
    return {k:v for k,v in result.items()if v.coeffs()}

def begin(Y,L,n):
    K=Set(L.D)
    idx=[K.lookup[fkey(g)]for g in factors()]
    tab={}
    for (e,i),v in Y.items():
        a=[0]*len(K.keys)
        for j,m in zip(idx,e,strict=True):a[j]+=m
        k=tuple(a)
        if k not in tab:tab[k]=Mat(n+1,3)
        assert v.prec>n
        for l,p in enumerate(v.coeffs()[:n+1]):tab[k][l,i]+=p
    return tab

def solve(N,col,rev=False,original=None,show=False,packed=True):
    t=monotonic()
    Y=project(N,col,original)
    print('projected',col,len(Y),round(monotonic()-t,2),flush=True)
    n=6
    order=(1,0,3,2)if rev else(1,0,2,3)
    Z=MZV(n)
    st=layers(Z,order)
    tab=begin(Y,st[0],n)
    del Y
    for j,L in enumerate(st):
        if j in (1,2) and len(tab)>1000:tab=compact(tab,L.D,show)
        if packed and j in (1,2):
            from v20rfsplit import strong
            tab=strong(tab,L,n+1,1,show)
        else:tab=forward(tab,L,show)
        print('reduced',j,len(tab),round(monotonic()-t,2),flush=True)
    assert list(tab)==[()]
    rows0=coefficients(tab[()],st[-1].out,Z,n)
    y=multiply(rows0,multiply(gamma_ratio((-1,),(1,1),n),[8*(-1)**j for j in range(n+1)]))
    obj=dict(order=order,packed=packed,color=colors[col],original=original,b={str(i-n):str(x)for i,x in enumerate(y)if x})
    tag='dbl_'+colors[col]+('_k'+str(original)if original is not None else '')
    if rev and filename(N,tag).exists():assert obj['b']==load(N,tag)['b']
    save(N,tag+('_reverse'if rev else ''),obj)
    print('done',col,obj['b'].get('-3','0'),round(monotonic()-t,2),flush=True)
    return obj

if __name__=='__main__':
    from v20rfguard import guard
    guard(990)
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('N',type=int)
    p.add_argument('cols',type=int,nargs='*',default=[4,0,1,2])
    p.add_argument('--reverse',action='store_true')
    p.add_argument('--original',type=int)
    p.add_argument('--show',action='store_true')
    p.add_argument('--packed',action='store_true',default=True)
    p.add_argument('--direct',action='store_false',dest='packed')
    args=p.parse_args()
    for col in args.cols:solve(args.N,col,args.reverse,args.original,args.show,args.packed)

