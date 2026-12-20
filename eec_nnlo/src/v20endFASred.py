"""Fixed-s Gram descent of all m3=-1 terms. E and R poles remain separate."""
from v20endFAJ7red import (Q,K,x,y,r,s,E,A,T,W,H,b,D,S,chart,original,
                           groups,results,defaultdict,lru_cache,Counter,json)
from v20endFAsplit import split60

B=(1-b)*(1-2*b)*(1-3*b)
L=13
@lru_cache(None)
def shift(a,h,t):
    return x**(a+L)*y**(h+L)*r**(t+L)
def beta(c,i):
    # Coefficients of u^(-1), 1, u after dividing the cut by xy(x+y+r).
    if not i:
        v={0:(0,-2*(b*b-2*b-3),-2*(2*b*b-3*b-1)),
           1:(0,3*b*b-4*b-7,5*b*b-3*b-6),
           2:(2*b+2,-b*b+3*b+4,-(3*b*b-3*b-4)/2),
           4:(-4,-6,-(b+4)/2)}[c]
    else:
        v={0:(0,-2*(-b*b+2*b+3),-2*(b*b-b+2)),
           1:(0,-3*b*b+4*b+7,2*b*b+b+1),
           2:(2*b+2,b*b+b,-(b*b-b)/2),
           4:(-4,-2,-b/2)}[c]
    return tuple((1+b)*t for t in v)
def exact(u,v):
    q,m=divmod(u,v)
    assert not m
    return q
def alpha(c):
    z,k,h=beta(c,0)
    return B*k-exact(B*z*(3*b-2),2*b-2)-exact(B*h*(2*b-1),3*b-1)
def ibp(i,c):
    z,k,h=beta(c,i)
    if not i:
        return {-2:(-exact(B*z,2*b-2),(-1,3,-1)),
                -1:(-exact(B*h,3*b-1),(-1,2,0))}
    return {-2:(exact(B*z,2*b-2),(0,3,-2)),
            -1:(exact(B*k,2*b-1),(0,2,-1)),
            0:(B*h/2,(0,1,0))}
def numerator(i,c):
    Rn,N,M,G=chart(i)
    V=[K.constant(0),K.constant(0)]
    for p,Y in split60(c)[0].items():
        if 1+3*i not in p:continue
        for j,X,d,q,_ in Y:
            a,h,t,z=X
            e,g,l,f,k=d
            m=g if i else k
            assert z+2==m+f
            u=int(l<0)
            v=m+f+l+u
            assert (e>=0 or u==0)and l+u>=0
            V[u]+=q*b**j*shift(a-v,h-v,t-v)*E**(e+3*(1-u))*M**m*N**f*Rn**(l+u)
    V=[B*p for p in V]
    for m,(pol,(a,h,t))in ibp(i,c).items():
        j=(m*G+b*E*G.derivative(4))*E**(m+2)if m else E**3*G.derivative(4)
        V[0]-=pol*j*shift(a-3,h-3,t-3)
    if not i:V[0]-=alpha(c)*S*E**3*shift(1,1,0)
    return V

def separate(P,Q0):
    # R=(A−xy−xrE)/(yr). Quotient extraction at E*=(A−xy)/(xr).
    T0=K.constant(0)
    V=K.constant(0)
    for (a,h,t,z,e,f,g,k,m,j),p in Q0.terms():
        a,h,t,z,e,f,g,k,m,j=map(int,(a,h,t,z,e,f,g,k,m,j))
        assert min(a,t)>=e
        w=p*s**z*A**f*T**g*W**k*H**m*b**j
        T0+=w*x**(a-e)*y**h*r**(t-e)*(A-x*y)**e
        for n in range(e):
            V-=w*x**(a-n-1)*y**(h+1)*r**(t-n)*E**(e-n-1)*(A-x*y)**n
    assert y*r*(Q0-T0)==V*(A-x*y-r*x*E)
    return P+E**3*V,T0

@lru_cache(None)
def restored(i,p):
    _,_,_,_,_,a,t,w,h,_=original(i)
    return (a**max(p[0],0)*t**max(p[1],0)*w**max(p[2],0)*h**max(p[3],0))

def output(c):
    out=defaultdict(lambda:defaultdict(Q))
    for i in (0,1):
        for branch,P in enumerate(separate(*numerator(i,c))):
            for (a,h,t,z,e,f,g,k,m,j),v in P.terms():
                a,h,t,z,e,f,g,k,m,j=map(int,(a,h,t,z,e,f,g,k,m,j))
                Z=(f-1,g-1,k-1,m-1)
                assert z or any(d>=0 for d in Z)
                I=tuple(n for n,d in zip((7,13,15),Z)if d<0)
                for q,w in restored(i,Z).terms():
                    X=tuple(int(M+N)for M,N in zip(q,(a-L,h-L,t-L,z-1-int(m==0))))
                    d=tuple(int(M+N)for M,N in zip((q[4],q[6],q[5],q[7],q[8]),(e-3*(1-branch),-int(not i and not m),
                                   -branch,0,-int(i and not m))))
                    assert sum(X)==2*len(I)-5
                    p=tuple(h for h,l in enumerate(d)if l<0)
                    out[I,p,()][j,X,d]+=w*v
    return {k:[(j,X,d,p,60)for (j,X,d),p in sorted(V.items())if p]
            for k,V in sorted(out.items())if any(V.values())}
def save(c):
    T=output(c)
    if c==4:
        from v20jetdbl_over import read as ref
        assert T==ref()
    print(c,alpha(c),sum(map(len,T.values())),flush=True)
    for k,V in T.items():
        print(k,len(V),min(d[0]for j,X,d,q,_ in V),min(X[3]-d[1]-d[3]-d[4]for j,X,d,q,_ in V),flush=True)
    data=[(k,[(j,X,d,str(v))for j,X,d,v,_ in Z])for k,Z in T.items()]
    (results/f'v20endFAS_rows_{c}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
    return T
def read(c):
    data=json.loads((results/f'v20endFAS_rows_{c}.json').read_text(encoding='utf8'))
    return {tuple(map(tuple,k)):[(j,tuple(X),tuple(d),Q(v),60)for j,X,d,v in V] for k,V in data}
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:save(int(arg))
