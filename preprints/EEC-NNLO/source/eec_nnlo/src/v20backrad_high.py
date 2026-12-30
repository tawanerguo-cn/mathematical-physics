"""Exact expansion of the higher rapidity poles through b^0.
Each run in rational arithmetic evaluates zeta_2,zeta_3 at one interpolation point.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_rvwide import *
from v20backrad_ib import compact
from v20backrad_two import H,coeff,pair
from v20backrad_rvmore import allrows
from functools import cache
@cache
def Hn(m,j):
    return sum((Q(1,k**j)for k in range(1,m+1)),Q(0))
def setzeta(u,v):
    global ZETA
    ZETA=(0,0,Q(u),Q(v),Q(2*u*u,5))
    for f in (logder,digamma,beta,innerG,outer,inner,powers,integrated,loopjet,bubble,dg,intB):
        f.cache_clear()
@cache
def logder(n,a):
    # b * (psi(n+a*b) + Euler)
    k=n-1 if n>0 else -n
    return P([-Q(1,a)if n<=0 else 0,H(k)]+[
        (a**(i-1))*((-1)**i*ZETA[i]+((-1)**(i-1)if n>0 else 1)*Hn(k,i))
        for i in range(2,5)])
@cache
def digamma(n,a):return logder(n,a)
def gprod(r,N,D=()):
    # b^r times a product of gamma functions with its Euler factor stripped
    q=Q(1);s=P([])
    for sign,L in ((1,N),(-1,D)):
        for n,a in L:
            assert n>0 or a
            if n<=0:r-=sign
            c=coeff(n)/(a if n<=0 else 1)
            q=q*c if sign==1 else q/c
            if a:s+=sign*a*logder(n,a)
    assert r>=0,(r,N,D)
    if r>4:return P([])
    f=[q]
    for j in range(1,5-r):
        f.append(sum(s[i]*f[j-i]for i in range(1,j+1))/j)
    return P([Q(0)]*r+f)
def B0(i,j):
    return beta(i,0,j,0)
@cache
def beta(i,s,j,t):
    # b times the finite part in eta of B(i+s*b+eta, j+t*b-eta).
    if s+t==0 and i+j<=0:return P([])
    if t==0 and j<=0:return beta(j,t,i,s)
    if s==0 and i<=0:
        G=gprod(0,[(j,t)],[(i+j,t)])
        return jet(G*coeff(i)*(pair(0,H(-i))-digamma(j,t)))
    return gprod(1,[(i,s),(j,t)],[(i+j,s+t)])
@cache
def innerG(i,j):
    # b G(i,j).
    return gprod(1,[(1-i,1),(1-j,1),(i+j-1,-1)],[(i,0),(j,0),(2-i-j,2)])
@cache
def outer(z,m):
    # b G(-z, -h-m), b^2 d_eta G(-z+eta, -h-m).
    k=-z;t=-m-1
    N=[(1-k,1),(1-t,2),(k+t-1,-2)]
    D=[(t,-1),(2-k-t,3)]
    if k==0:return P([]),gprod(2,N,D)
    assert k==1
    g=gprod(1,N,D+[(k,0)])
    l=-digamma(1-k,1)+digamma(k+t-1,-2)-digamma(k,0)+digamma(2-k-t,3)
    return g,jet(g*l)
def rf(m,n):
    w=one
    for i in range(n):w*=m+i
    return w

@cache
def intB(u,v,d,e):
    # b^2 FP_eta int t^(u-1-eta) (1-t)^(v-1+eta) B_t(d+b,e+b).
    # Partial fractions and direct integration by parts, valid for all b.
    B=beta(d,1,e,1)
    def left(k):
        if k:return b*(B-beta(d+k,1,e,1))/k
        return -B*(digamma(d,1)-digamma(d+e,2))
    def right(k):
        if k:return b*(beta(d,1,e+k,1)-(B if k<0 else 0))/k
        return B*(digamma(e,1)-digamma(d+e,2))
    if v>0:out=sum((-1)**j*comb(v-1,j)*left(u+j)for j in range(v))
    elif u>0:out=sum((-1)**j*comb(u-1,j)*right(v+j)for j in range(u))
    else:
        out=sum(comb(j-v,j)*left(u+j)for j in range(1-u))
        out+=sum(comb(j-u,j)*right(v+j)for j in range(1-v))
    return jet(out)
@cache
def inner(tag,x,y,r,p,exterior):
    # b^2 FP_radial, b*Res_radial for the additional X3 log derivative.
    if tag=='G':
        T=innerG(-x,-y)
        if not exterior:return jet(T*B0(r,-p-r)),P([])
        F=beta(r,0,-p-r,2)
        res=rf(2*b-p,-r)*Q((-1)**(-r),factorial(-r))if r<=0 else P([])
        return jet(T*F),jet(T*res)
    if tag=='C':
        return jet(innerG(-x,-y)*beta(r,0,-p-r+2+2*x,2)),P([])
    assert tag=='A';n=-y
    out=P([])
    if x>=0:
        for j in range(x+1):
            R=gprod(1,[(n-1-j,-1)],[(n,0)])
            T=beta(r+1+j-n,1,-r-p+1-j+2*x,1)
            out+=R*T*comb(x,j)*rf(1+x-j+b,j)
    else:
        m=-x
        G=gprod(0,[(m+n-1,-1)],[(n,0),(m,0)])
        for j in range(m):
            u=-r-p-j;v=r
            out+=G*comb(m-1,j)*(-1)**j*intB(u,v,1-m+j,2-m-n)
    return jet(out),P([])

@cache
def dg(x,y):
    # beta^2 times derivative in -y of G(-x,-y).
    X=-x;Y=-y
    if Y>0:
        d=-digamma(1-Y,1)+digamma(X+Y-1,-1)-digamma(Y,0)+digamma(2-X-Y,2)
        return jet(innerG(X,Y)*d)
    return gprod(2,[(1-X,1),(1-Y,1),(X+Y-1,-1)],[(X,0),(2-X-Y,2)])*((-1)**(-Y)*factorial(-Y))

@cache
def powers(shape0,L):
    l,h,total,J,W=shape0
    N=[(L,-1),(l-L,1),(h-L,1)]
    D=[(l,0),(h,0),(total-2*L,2)]
    def pref(*ints):
        return gprod(2,N+[(i,1)for i in ints],D+[(i+1,1)for i in ints])
    if J==(0,0):return ((-L,1,0,0,pref()),)
    if W==(0,0):return ((0,0,0,0,pref()),)
    if J==W==(1,0):return ((0,0,-L,1,pref()),)
    T=defaultdict(pp)
    def add(m,rec,q,*ints):
        for i in range(m+1):
            f=1+i-L
            v=q*((-1)**(m-i)*comb(m,i))*pref(*ints,f)
            d=-m-1 if rec else m-i
            T[d,0,f,1]+=v
            T[d+(0 if rec else f),0 if rec else 1,0,0]-=v
    if J==(1,0):
        for m,q in mon(W):add(m,1,q)
    elif W==(1,0):
        for m,q in mon(J):add(m,0,q)
    else:
        for m,q in mon(J):
            for n,t in mon(W):
                add(m,0,q*t,m+n+2-L);add(n,1,q*t,m+n+2-L)
    return tuple((*k,v)for k,v in T.items()if v)

@cache
def integrated(shape0,L,r0,p0):
    F=P([]);R=P([])
    for dr,db,dp,dc,q in powers(shape0,L):
        d=r0+dr;p=p0+dp
        F+=q*beta(d,db,-p-d,3-dc-db)
        if d<=0 and not db:R+=q*rf((3-dc)*b-p,-d)*Q((-1)**(-d),factorial(-d))
    return jet(F),jet(R)


@cache
def loopjet(sl,base,a0,L):
    # returns b^2 times the beta integral including Gamma(L-b), and two X powers
    n=len(a0);a0=tuple(a+1 for a in a0)
    if sl==2:
        assert all(k==z for i,j,k in base)
        left={i for i,j,k in base};right={j for i,j,k in base}
        assert len(left)*len(right)==len(base)
        l=sum(a0[j]for j in left);r=sum(a0[j]for j in right)
        N=[(L,-1),(l-L,1),(r-L,1)]+[(i,0)for i in a0]
        D=[(l,0),(r,0),(sum(a0)-2*L,2)]
        return gprod(2,N,D),(0,0),(0,0)
    F={(i,j):k for i,j,k in base}
    assert n in (4,5)
    # The two unscaled beta coordinates are the central ones in the box.
    a,p,q,d,*tail=a0
    N=[];D=[];ex=[]
    if n==5:
        e=tail[0]
        if (0,4) in F:
            if F[0,3]==F[1,3] and F[0,4]==F[1,4]:
                ex.extend(((F[0,3],-d,0),(F[0,4],-e,0)))
                F[0,3]=F[1,3]=z
            else:assert F[0,3]==F[0,4] and F[1,3]==F[1,4]
            N.extend(((d,0),(e,0)));D.append((d+e,0))
            d+=e
        else:
            assert F[1,4]==F[2,4]
            N.append((e,0));L-=e
            ex.append((F[1,4],-e,0))
    ex.extend(((F[0,2],d-L,1),(F[1,3],a-L,1),(F[0,3],L-a-d,-1)))
    N.extend(((L-a,-1),(L-d,-1),(a+d-L,1),(p+a-L,1),(q+d-L,1)))
    D.append((p+q+a+d-2*L,2))
    def shift(m):return tuple(sum(e[k] for e in ex if e[0]==x(m))for k in (1,2))
    return gprod(2,N,D),shift(1),shift(2)

@cache
def bubble(x,y):
    i,s=x;j,t=y
    N=[(1+i,1+s),(1+j,1+t),(-1-i-j,-1-s-t)]
    D=[(-i,-s),(-j,-t),(2+i+j,2+s+t)]
    assert all(n>0 or a for n,a in N),(x,y)
    if any(n<=0 and a==0 for n,a in D):return P([])
    return gprod(1,N,D)


def pre(rv=False):
    q=gprod(0,[],[(2,1)])
    if rv:q=jet(q*(1-3*ZETA[2]*b**2+Q(3,2)*ZETA[2]**2*b**4))
    return q
@cache
def rrderiv():
    from v20backrad import candidates,pieces
    out=[P([])for _ in range(7)]
    for i,R,F,w in candidates():
        src=defaultdict(list)
        for c,j,t,n,d in R:src[t].append((c,Q(n,d)*b**j))
        for t,v,r in w:
            rem=sum(k<<l for l,k in enumerate(r))
            for d,n in pieces(F,v,rem,2).items():
                if max(d[:3])<0 and d[-1]:
                    tensor=1-2*b if d[:3]==(-1,-2,-1)else one
                    for c,q in src[t]:
                        out[c]+=q*n*tensor*d[-1]*b**(d[-1]-1)/6
            if rem==15:
                for d,n in pieces(F,v,0,3).items():
                    assert d==(-1,-1,-1,0,0,0,0)
                    for c,q in src[t]:out[c]-=q*n
    return out
def rr(mirror=False):
    D=defaultdict(pp)
    for k in (3,2):
        for u in (0,3,1,2):
            for (col,z,m,tag,x,y,r,p),q in compact(u,k,mirror).items():
                g,d=outer(z,m)
                f,a=inner(tag,x,y,r,p,u in (0,3))
                D[k,col]+=jet(q*(g*f+(d*a if u==3 else 0))*pre()/4)
    J=gprod(2,[(0,1)]*3+[(1,-2)],[(0,3)])
    for c,w in enumerate(rrderiv()):
        D[2,c]+=jet((5+5*b)*D[3,c]+b*w*pre()*J/4)
    return {(name,c):D[k,c]for k,name in ((3,'lp'),(2,'nlp'))for c in range(7)}

def rawdiag(sl,mirror=False):
    plans=[tuple(bymask(e,tuple(M)))for e,M,R in getlines('RV')]
    out=defaultdict(pp);tm=time.monotonic();old=-150
    for i,j,col,Y in allrows(1):
        a0,ext,H,m,U,S,B,D=plans[i][j]
        if m!=sl:continue
        if mirror:
            def rev(g):return sum(1<<(3-i)for i in range(4)if (g>>i)&1)
            ext,H=tuple(sorted(map(rev,ext))),tuple(map(rev,H))
            U=tuple(t[::-1]for t in U)
            perm=tuple(E.index((3-j,3-i))for i,j in E)
            Y=[(d[::-1],lap,tuple(e[j]for j in perm),nu,nb,q)for d,lap,e,nu,nb,q in Y]
        if len(H)==5 and m==3 and (1,2)!=S:
            H=H[::-1];U=U[::-1];Y=[(d,lap,e,nu[::-1],nb,q)for d,lap,e,nu,nb,q in Y]
        base,_=raw_loop(3,H,U,m)
        if i>old+150:
            print(i,round(time.monotonic()-tm),len(out),flush=True);old=i
        for d,lap,e,nu,nb,q in Y:
            L=len(H)-2-lap
            w=P([0]*nb+[Q(q)])
            for k in range(1,2+int(min(d)>=1)):
                rem=tuple(t+1-k for t in d)
                if m==2:assert max(rem)<=1
                for sb in ([m-5,-2,-4]if m==2 and k==1 else [m-5]):
                    rem0=outkernel(3,ext,tuple(e),sb,k,rem)
                    for gap,raw in rem0.items():
                        for y,t,l,n in inker(3,H,U,m,L,sum(nu),gap):
                            v=plus(nu,t)
                            co=jet(w*n)
                            for h,q0 in raw:
                                xx,yy,zz,g,*rest=plus(h,y)
                                assert not any(rest)and zz==0
                                for (i0,j0),p in polyXY(g,0,0).items():
                                    out[k,col,sb,base,v,l,xx+i0,yy+j0]+=jet(co*q0)*p
    return {k:v for k,v in out.items()if v}

def rvdiag(sl,raw):
    out=defaultdict(pp)
    for (k,col,sb,base,v,l,xx,yy),q in raw.items():
        h,xt,yt=loopjet(sl,base,v,l)
        if h:out[k,col,sb]+=jet(q*h*bubble(plus(xt,(xx,0)),plus(yt,(yy,0))))
    A=pre(True)/4;res={}
    for c in range(7):
        res['lp',c]=jet(out[2,c,sl-5]*A)
        res['nlp',c]=jet((out[1,c,sl-5]+(5+5*b)*out[2,c,sl-5])*A)
        if sl==2:res['der',c]=jet((out[1,c,-2]-out[1,c,-4])*A)
    return res

def rvone(der,mark=''):
    out=defaultdict(pp)
    for u in (0,1,2):
        for k in (2,1):
            for col,sh,L,(tag,x,y,r,p),q in readwide(u,k,mark):
                if u==1:
                    B=powers(sh,L)
                    assert len(B)==1 and B[0][:4]==(0,0,0,0)
                    v=inner(tag,x,y,r,p,False)[0]*B[0][-1]
                else:
                    F,R=integrated(sh,L,r,p)
                    v=P([])if tag=='D'else F*innerG(-x,-y)
                    if u==2:v+=dg(x,y)*R
                out[k,col]+=jet(q*v)
    A=-pre(True)/2;res={}
    for c in range(7):
        res['lp',c]=jet(out[2,c]*A)
        res['nlp',c]=jet((out[1,c]+(5+5*b)*out[2,c])*A+der['der',c])
    return res

def convert(W):
    import sympy as s
    A,B,C,D=W
    def N(x):return s.Rational(int(x.p),int(x.q))
    return s.expand(N(A)+N((B-C)/2)*s.pi**2/6+N((B+C)/2-A)*s.pi**4/36+N(D-A)*s.zeta(3))
def run(wh,mirror=False):
    sl=int(wh[-1])if wh.startswith('rvtop')else 0
    old=('rvtop'+str(sl)if sl else 'two'if wh=='rr'else 'rvone')
    prev=json.loads((results/f'v20backrad_{old}.json').read_text())
    n=4 if wh=='rvone' else 3
    if sl:raw=rawdiag(sl,mirror)
    if wh=='rvone':
        H0=json.loads((results/'v20backrad_deltajet.json').read_text())
    R=[];der=[]
    for a,c in ((0,0),(1,0),(-1,0),(0,1)):
        setzeta(a,c)
        if wh=='rr':
            M=rr()
            M1=rr(True)
            assert M1==M,(a,c,[(k,M[k]-M1[k])for k in M if M[k]!=M1[k]])
        elif sl:
            M=rvdiag(sl,raw)
            if sl==2:
                der.append([[str(M['der',i][j])for j in range(5)]for i in range(7)])
        else:
            delta={('der',i):P(list(map(Q,v)))for i,v in enumerate(H0[len(R)])}
            M=rvone(delta,'m'if mirror else '')
        print(wh,a,c,'OK',flush=True);R.append(M)
    out={}
    for i,color in enumerate(colors):
        out[color]={}
        for name in ('lp','nlp'):
            W=[str(convert([M[name,i][j]for M in R]))for j in range(n+1)]
            assert W[:2]==prev[color][name],(color,name,W,prev[color][name])
            out[color][name]=W
    print(json.dumps(out))
    if mirror:
        assert out==json.loads((results/f'v20backrad_high_{wh}.json').read_text())
        if der:assert der==json.loads((results/'v20backrad_deltajet.json').read_text())
        print('full mirror passed',wh)
        return
    (results/f'v20backrad_high_{wh}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    if der:(results/'v20backrad_deltajet.json').write_text(json.dumps(der,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    run(sys.argv[1],'--mirror' in sys.argv)

