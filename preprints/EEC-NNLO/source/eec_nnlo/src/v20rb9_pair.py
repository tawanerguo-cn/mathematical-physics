"""The two opposite edges and two masses. A regular-singular ten-component solution."""
from v20rb9_power import *
from v20rv_fuchs import eye

def start_I(h,m,p,N):
    P=2*h+1+p;nu=3*h+64;H=nu+2-P
    term=C(1)/(nu+1)**2
    F=term
    for k in range(9*N):
        term*=(H+k)*(1+k)/(nu+2+k)**2
        F+=term
    for i in range(64,m,-1):
        nu=3*h+i
        v=-nu
        a=2*(1+(P-2)/v)/((nu+P-1)*(nu+2-P))
        c=1+2*(P-1)/v+a*(P-1)**2
        F=a-c*F
    return F

def system(h,N,g=15,p=4):
    P=2*h+1+p
    H=h+g
    n=g+p-2
    A=Mat(10,10);B=Mat(10,10)
    V=Mat(10,1)
    V[2,0]=1
    for m,q,i in [(n,p,0),(n,p-1,4),(n+1,p-1,6)]:
        nu=3*h+m;Q=2*h+1+q
        V[i,0]=start_I(h,m,q,N)
        K=(nu+Q)*(nu+1-Q)
        A[i,i+1]=1;A[i+1,i+1]=1-Q
        B[i,i]=Q;B[i+1,i]=K;B[i+1,2]=-1
    k=3*h+n+1
    V[3,0]=1/k
    A[3,3]=-k;A[3,2]=1;B[3,3]=1
    V[8,0]=V[4,0]/(P-1);V[9,0]=V[6,0]/(P-1)
    A[8,8]=1-P;A[8,4]=1
    B[8,8]=2-H;B[8,9]=H-1;B[8,4]=-1
    A[9,8]=P+H-3;A[9,9]=-H
    B[9,8]=3-P-H;B[9,9]=P+H-2
    for j,w in [(0,2*(P-1)/(H-1)),(3,-2/(H-1)),(4,1)]:
        A[9,j]=w;B[9,j]=-w
    assert all(abs(z)<R('1e-55')for z in (A*V).entries()),(A*V)[9,0]
    I=eye(10)
    W=V
    for i in range(1,2*N):
        V=(i*I-A).solve(((i-1)*I-A-B)*V/2).mid()
        W+=V
    return Sys(A,B,W)

ell=AP([0,1]);xi=AP([1,-1])
def polyadd(*T):
    V={}
    for row,c in T:
        for k,p in row.items():V[k]=V.get(k,AP([]))+p*c
    return V

def reduction(h,g=15,p0=4):
    eta=2*h+1
    n=g+p0-2
    fac=shifts(h,n,p0)
    @lru_cache(None)
    def I(H,p):
        m=H+p-1
        if m==n+1 and p==p0-1:return {6:ell}
        G=fac(m,p)[0]
        out={}
        for (l,j),q in G.items():
            w=l+p0-p
            assert w>=0
            out[j]=out.get(j,AP([]))+ell**w*q
        return out
    @lru_cache(None)
    def gauss(d,k,w):
        # L^w int t^(3h+k-1)(1-xt)^(-d)
        assert d>=1 and k<=n+1 and w>=1
        if d==1:
            if k==n+1:return {3:ell**(w-1)}
            return polyadd(({2:ell**w},1/(3*h+k)),(gauss(1,k+1,w),xi))
        assert w+1>=d
        return polyadd(({2:ell**(w+1-d)},Q(1,d-1)),(gauss(d-1,k,w),-(3*h+k+1-d)/(d-1)))
    @lru_cache(None)
    def edge(H,p,d):
        if d==0:return I(H,p)
        t=h+H-1
        return polyadd((gauss(d,H+p+d-1,p0-p),1/t),(edge(H-1,p+1,d-1),-(eta+p)/t))
    @lru_cache(None)
    def source(H,p):
        return polyadd((edge(H-1,p-1,1),2*ell),(I(H-1,p-1),-1),(I(H,p-1),1))
    @lru_cache(None)
    def uv(H,p):
        P=eta+p
        t=4*P-10
        c=(P-2)/t
        return polyadd((F(H-2,p),c),(F(H-1,p),-2*c),(F(H,p),c),
            (edge(H-2,p-1,1),ell*(-2/t)),(edge(H-1,p-1,1),(1-2*xi)*ell*(-2/t)),(I(H-1,p-1),ell*(4/t)))
    @lru_cache(None)
    def W(H,p):
        return polyadd((I(H-1,p-1),1/(eta+p-1)),(uv(H,p+1),-xi))
    @lru_cache(None)
    def F(H,p):
        P=eta+p
        if p==p0:
            assert H<=g+1
            if H>=g:return {8+H-g:ell}
            t=h+H+1
            v=1/(4-P-t)
            return polyadd((F(H+1,p),v*((4-2*P)*xi+(P-1)+(1-t)*(1+xi))),
                           (F(H+2,p),v*(t-1)*xi),(source(H+1,p),-v))
        assert p<p0
        t=h+H
        Y=polyadd((W(H,p),4-P-t),(W(H+1,p),t-1),(source(H,p),1))
        assert all(v[0].contains(0)for v in Y.values())
        return {i:AP(q.coeffs()[1:])*(1/(P-1))for i,q in Y.items()}
    return F,edge,gauss

def point448(h,N):
    f=system(h,N)
    F,E,G=reduction(h)
    def value(w):
        return sum(v(half)*f.v[i,0]for i,v in w.items())*2**(2*h+5)
    for H,p in [(15,4),(10,4),(6,3),(2,1),(3,0)]:
        print(H,p,value(F(H,p)).str(20),flush=True)

def encoded(poly):
    t=defaultdict(lambda:defaultdict(dict))
    for m,c in poly.compose(hh,LL,cg,al0,pp).terms():
        h,x,k,u,v=map(int,m)
        t[k,u,v][x][h]=c
    out={}
    for key,R0 in t.items():
        J=[]
        for n in range(max(R0)+1):
            d=R0.get(n)
            if not d:J.append(None);continue
            J.append(AP([d.get(i,0)for i in range(max(d)+1)]))
        out[key]=J
    return out

def compile_pair(T):
    top,m,W,D,G=groups(compile448(T))
    return top,m,[(i,k,encoded(v))for i,T in enumerate((W,D,G))for k,v in T.items()]

def project_pair(h,tab,N):
    top,m,rows=tab
    t=monotonic()
    F=system(h,N)
    bulk,edge,gauss=reduction(h)
    eta=2*h+1
    @lru_cache(None)
    def weight(p):return mult(eta,p)
    out=defaultdict(lambda:AP([]))
    S=scaled(h)
    for i,k,D in rows:
        if i==0:
            p,H,_=k
            a=weight(p-1)
            Y=bulk(H,p)
        elif i==1:
            p,H,d,f=k
            a=weight(f)
            Y=edge(H,p,d)
        else:
            p,q,j,w=k
            a=weight(p-q)*weight(p-j)/weight(p)
            Y=gauss(q,w,4+q-p)
        for tag,row in D.items():
            Z=AP([c(h)if c is not None else C(0)for c in row])*(a/S)
            for r,v in Y.items():out[tag,r]+=Z*v
    ans=defaultdict(dict)
    for ((c,u,s),k),v in out.items():
        for j,a in enumerate(v.coeffs()):
            if a:ans[j-top-4,0,u-2,s,0][(448,colors[c]),k]=a
    return F,ans,-top-m

def transfer_pair(h,table,N,angles=('0.5',),shift=None):
    ctx.prec=max(ctx.prec,815)
    h=h.mid()
    F,G,p=project_pair(h,table,N)
    return outer_fast(F,G,p,h,N,angles,shift or '1e-22',reg='1e-17' if N<192 else '1e-20')

def compare_pair():
    import json
    ctx.prec=900
    t=monotonic()
    table=compile_pair(data((448,)))
    print('compiled',len(table[-1]),monotonic()-t,flush=True)
    h=C('6.375');x=C('.0032');q=C('.4');al=C('.008');s=C('.32')
    f,G,p=project_pair(h,table,240)
    print('G',len(G),min(j[0]for j in G),max(j[0]for j in G),monotonic()-t,flush=True)
    Y=f.values(['.0032'],750,True)['.0032']
    V=defaultdict(lambda:C(0))
    for (k,u,r,n,l),weight in G.items():
        w=x**p*(1-x)**(k-2*h-1)*q**u*al**r*(1-s)**n*(1-al)**l*B(h,h)
        for (key,i),v in weight.items():V[key]+=v*w*Y[i,0]
    ref=json.loads((root/'results/v20master_trace.json').read_text(encoding='utf8'))
    for row in ref['rows']:
        for col,v in row['inner'].items():
            if (row['id'],col)in V:
                y=V[row['id'],col]
                print(row['id'],col,v,y.str(14),float((y/v-1).real))
    print(monotonic()-t,flush=True)

if __name__=='__main__':
    ctx.prec=510
    h=C('1.043')
    point448(h,180)
    compare_pair()
