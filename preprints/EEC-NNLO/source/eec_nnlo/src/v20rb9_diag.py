"""Diagonal quartet kernels when S=U. The noninteger branches combine into one triangular system."""
from v20rb9 import *
from v20rb9_fast import outer_fast,eye,stack,blocks,moment

@lru_cache(None)
def expand(k):
    p,o,A,D,w,W,r,s,l,e,f=k
    assert s==0 and l<=0
    out=defaultdict(Q)
    n=-l
    X0=(a+d)*(y+z)-Rw*a*y-Tw*d*z
    for t in range(n+1):
        for m,c in (X0**t).terms():
            i,j,b,q=map(int,m[:4])
            weight=c*comb(n,t)*prod(mult(g,n0)for g,n0 in zip(A+D,(i,j,b,q)))
            if weight:
                v=w-int(m[8]);u=W-int(m[9]);P=p+t
                I=sum(A)+t;Z=sum(D)+t
                atom=(i+A[0],b+D[0],v,j+A[1],q+D[1],u)
                wt=P,o+t,n-t,I,Z,v,u
                out[wt,atom,t,Z-P,P-I+o+n+t-e,-v-u-Z]+=weight
    return [(k,v)for k,v in out.items()if v]

def compile_diag(T):
    tmp=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        for c,n,m,v,d in rows:
            for kernel,(f,u,al,s,inv,hp),w in trace_blocks(e,m):
                tmp[kernel,f,u,al,s,inv,hp][idx,colors[c],n]+=Q(v,d)*w
    tab=defaultdict(lambda:defaultdict(Q))
    for (k,f,u,al,s,inv,hp),qq in tmp.items():
        for (wt,atom,x,j,K,g),v in expand(k):
            assert x+f>=0
            if not k[6]:j+=g;K=g=0
            row=tab[wt,atom,x+f,j,K,g,u,al,s,inv,hp]
            for key,a0 in qq.items():
                if a0:row[key]+=a0*v
    return {k:{q:c for q,c in w.items()if c}for k,w in tab.items()if any(w.values())}

def diag_data(tab):
    P={z[0][0]for z in tab}
    q={-v-u for (p,o,n,I,Z,v,u),*k in tab}
    D={p+v+u for (p,o,n,I,Z,v,u),*k in tab}
    Y={t for k in tab for t in (k[1][:3],k[1][3:])}
    lo=min(i for a,b,i in Y if a>0 and b>0)
    return min(q),min(D),lo

def triangular(h,lo):
    a=h+lo
    f=half.hypgeom_2f1(1,-a,1-a)
    g=-C.pi()*a/(2*C.pi()*h).sin()*half**a
    return Sys(Mat([[0,0,0],[-a,a,0],[0,-2*a,2*a]]),
               Mat([[0,0,0],[a,0,0],[0,2*a,0]]),
               Mat([[1],[f+g],[f*f+2*f*g]]))

def normalized(h,tab):
    low,bt,lo=diag_data(tab)
    aa=h+lo
    @lru_cache(None)
    def poly(i,j,w):
        r=defaultdict(lambda:C(0))
        if min(i,j)<=0:
            for k in range(1-min(i,j)):
                c=mult(i,k)*mult(j,k)/(mult(1-h-w,k)*factorial(k))
                if c:
                    for p in range(k+1):r[-p,0]+=c*comb(k,p)*(-1)**p
            return dict(r)
        r[1,1]=C(1)
        steps=[-h-n for n in range(lo,w)]+list(range(1,i))+list(range(1,j))
        for t in steps:
            new=defaultdict(lambda:C(0))
            for (l,p),v in r.items():
                new[l,p]+=v*(1-C(l)/t)
                new[l+1,p]+=v*(l+aa*p)/t
                if p:new[l,0]-=v*aa/t
            r=new
        return dict(r)
    @lru_cache(None)
    def kernel(atom):
        v=defaultdict(lambda:C(0))
        for (i,l),a in poly(*atom[:3]).items():
            for (j,m),b in poly(*atom[3:]).items():v[i+j,l+m]+=a*b
        return dict(v)
    A=1-2*h+low;D=4*h+bt
    beta0=1/B(A,D)
    @lru_cache(None)
    def weight(wt):
        p,g,n,i,j,v,u=wt
        r=-v-u-low;s=p+v+u-bt
        P=2*h+1+p
        return (mult(2*h+1,p)*mult(h+g,n)*mult(P,-i)*mult(P,-j)
            *mult(h,v)*mult(h,u)/mult(2*h,v+u)*beta0*mult(A+D,r+s)/mult(A,r)/mult(D,s))
    rows=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (wt,atom,x,j,K,g,u,al,s,inv,hp),V in tab.items():
        factor=weight(wt)*h**hp
        p=wt[0];v,w=wt[-2:]
        for (i,c,n),q in V.items():
            rows[atom,p,-v-w-low,p+v+w-bt,x,j,K,g,u,al,s,inv][i,c]+=factor*q*(h-1)**n
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (atom,p,r,s,x,j,K,g,u,al,s0,inv),W in rows.items():
        for (t,l),v in kernel(atom).items():
            for key,w in W.items():
                out[t-p,r,s,x,j,K,g,u,al,s0,inv][key,l]+=w*v
    return A,D,lo,out

def stage_diag(h,table,N,delta='1e-27'):
    A,D,lo,rows=normalized(h,table)
    A+=C(delta)
    j0=min(t[0]for t in rows)
    base=triangular(h,lo).wt(0,j0-2*h-1)
    d0=max(i for w in rows.values()for key,i in w)+1
    if d0<3:
        cut=lambda m:Mat([r[:d0]for r in m.tolist()[:d0]])
        base=Sys(cut(base.A),cut(base.B),cut(base.v))
    I=eye(d0)
    m=max(j-j0+r+s for j,r,s,*_ in rows)
    # Put the initial Euler integral to the right of the redundant zero branch.
    m=max(m,12)
    F=base.euler(A+m,D,N)
    A0=base.A+(A+m)*I
    Z=Mat(d0,d0)
    U=(A0+base.B+D*I).inv()
    def join(C,D):return Mat([p+q for p,q in zip(C.tolist(),D.tolist())])
    M={m:[join(I,Z)],m+1:[join(Z,-U*base.B),join(U*A0,U*base.B)]}
    for k in range(m-1,-1,-1):
        T=(base.A+(A+k)*I).inv()
        L=I+D*T;H=I+T*(base.B+I);R=H+D*T
        out=[Mat(d0,2*d0) for i in range(m-k+1)]
        for i,u in enumerate(M[k+1]):
            out[i]+=L*u
            out[i+1]+=H*u
        for i,u in enumerate(M[k+2]):out[i+(k+2!=m+1)]-=R*u
        M[k]=out
    @lru_cache(None)
    def expand(j,r,s):
        if not j and not s:return M[r]
        if s:
            u=expand(j,r,s-1);v=expand(j,r+1,s-1)
            return [t-v[i] if i<len(v)else t for i,t in enumerate(u)]
        u=expand(j-1,r,s);v=expand(j-1,r+1,s)
        return [t-v[i-1] if i else t for i,t in enumerate(u)]
    keys=sorted({i for w in rows.values()for i,j in w})
    zero=lambda:Mat(len(keys),2*d0)
    Y=defaultdict(zero)
    for (j,r,s,x,t,K,g,u,al,p,inv),row in rows.items():
        V=Mat(len(keys),d0)
        for (key,i),v in row.items():V[keys.index(key),i]=v
        for i,R in enumerate(expand(j-j0,r,s)):
            Y[x,i,t,K,g,u,al,p,inv]+=V*R
    return F,keys,dict(Y)

def grouped253(h,table,N,delta='1e-27'):
    F,keys,O=stage_diag(h,table,N,delta)
    G=defaultdict(lambda:Mat(len(keys),6))
    for (x,i,j,K,g,u,al,s,inv),W in O.items():
        assert g==K==0
        for n in range(x+i+u+1):
            for p in range(inv+1):G[j+n,0,al-u+p,s,0]+=W*(comb(x+i+u,n)*comb(inv,p)*(-1)**(n+p))
    rows={k:{(keys[j],i):v for j,r in enumerate(X.tolist())for i,v in enumerate(r)if v}for k,X in G.items()}
    return F.wt(0,1-2*h),rows

def grouped257(h,table,N):
    F,keys,O=stage_diag(h,table,N,0)
    g0=min(k[4]for k in O)
    d0=F.A.nrows()
    assert d0==4
    D=defaultdict(lambda:Mat(len(keys),d0))
    for (x,i,j,K,g,u,al,s,inv),W in O.items():
        for n in range(g-g0+1):
            for p in range(inv+1):
                v=comb(g-g0,n)*comb(inv,p)*(-1)**(n+p)
                D[K+i+n,x+u-K,(j,al-u+p,s)]+=W*v
    Y,U=moment(F.wt(0,1-2*h+g0),3*h,D,N)
    G=defaultdict(lambda:Mat(len(keys),2*d0))
    for (x,r,(j,al,s)),W in U.items():
        assert x>=0
        for n in range(x+1):G[j+n+r,0,al,s,0]+=W*(comb(x,n)*(-1)**n)
    rows={k:{(keys[j],i):v for j,r in enumerate(X.tolist())for i,v in enumerate(r)if v}for k,X in G.items()}
    return Y,rows

def transfer257(h,table,N,angles=('0.5',),shift=None):
    ctx.prec=max(ctx.prec,650)
    h=h.mid()
    F,G=grouped257(h,table,N)
    return outer_fast(F,G,0,h,N,angles,shift or '1e-21',reg='1e-17' if N<195 else '1e-20')

def transfer253(h,table,N,angles=('0.5',),shift=None):
    ctx.prec=max(ctx.prec,745)
    h=h.mid()
    d1,d2=('1e-31','1e-15')if N<230 else ('1e-40','1e-19')
    F,G=grouped253(h,table,N,d1)
    return outer_fast(F,G,0,h,N,angles,shift or '1e-21',reg=d2)

if __name__=='__main__':
    ctx.prec=215
    h=C('1.043')
    for i in (253,257):
        t=monotonic()
        table=compile_diag(data((i,)))
        print(i,len(table),diag_data(table),monotonic()-t,flush=True)
        ka,kb,l,O=normalized(h,table)
        print(len(O),monotonic()-t,flush=True)
        print([(min(x[k]for x in O),max(x[k]for x in O))for k in range(11)])
        print('other',len({k[3:]for k in O}),len({k[:3]for k in O}),flush=True)
