"""Exact Taylor checks, direct Euler sum checks and all independent log^2 coefficients."""
from v20rfseven_guard import install
install(880)
from v20backm2_dsum import *
from mpmath import mp
from hashlib import sha256

def taylor():
    x,y,D,E=Q(5,7),Q(8,11),Q(9,17),Q(4,7)
    def val(h):
        return prod(a**i for i,a in zip(h,(x,y,D,E,1+x,1+y)))
    b=Q(1,19);r=Q(-2,13)
    def power(p,t):
        f=P([1,p[1]/p[0],p[2]/p[0]])-1
        return 1+f*t+f*f*(t*(t-1)/2)
    tau=P([0,1])
    edged=[P([1]),P([x]),tau*(E/y),tau*(D/x),P([y]),P([x*y,D+E-1,D*E/(x*y)])]
    masses={j:sum((h for i,h in zip(K,edged)if i&j==i),P())for j in range(16)}
    for n in (-2,-1,0):
        u=power(masses[15],n-3-2*b+r)
        for m in range(3):
            assert sum(p(b)*r**g*val(h)for h,g,p in sigma(n,m))==u[m]
    points=0;tree=set()
    for (sw,A,X),ids in geometry():
        for i,j in ids:
            tree.add(plan()[i][j][7])
        B=[Q(i,7)for i in range(1,len(A))]
        B.append(1-sum(B))
        U=[Q(4*i+1,9)for i in range(1,len(X)+1)]
        W=[P([a])for a in B]+[tau*u for u in U]
        C=A+X
        F=sum((W[i]*W[j]*masses[C[i]^C[j]]for i,j in combinations(range(len(W)),2)),P())
        assert not F[0]
        F=P(F.coeffs()[1:])
        s=B[-1]+(B[1]/(1+x)if len(A)==3 else 0)
        f0=B[0]*B[-1]*D/x
        for g,u in zip(X,U):
            f0+=u*(1+x)*(s if g in (1,8,9)else 1-s)*(y if g in (8,14)else 1+y if g in (9,15)else 1)
        assert F[0]==f0
        for k in (-1,1,2):
            exp=2*k-len(A)+len(X)
            c=k+len(X)-b
            G=power(F,-c)*power(sum(W,P()),exp-2*b)
            for m in range(3):
                q=sum(v*prod(c+t for t in range(j))*choose(exp,l)(b)*val(h)*
                      prod(x**p for x,p in zip(B+U,z))/f0**j for j,l,h,z,v in correction(A,X,m))
                assert G[m]==q,(A,X,m,G[m],q)
                points+=1
    for H in tree:
        for k in (0,3):
            P0=masses[12]**k
            for g in H:
                p=masses[g]
                if g in (6,9):p=P(p.coeffs()[1:])
                P0=P0*power(p,Q(-1))/p[0]
            for m in range(3):
                assert P0[m]==sum(val(h)*q for l,h,q in ext(H,k,2)if l==m)
                points+=1
    return points+9

def num():
    """For interior convergent points use the unexpanded Dirichlet 3F2 directly."""
    mp.dps=42
    b=mp.mpf(1)/8192
    def point(sw,a,f,d,L,R,i,j):
        delta=mp.mpf('2e-10')
        u=2*sw-1
        X=(-1+u*delta)*b;Y=(3-(1+u)*delta)*b
        A=a+b;C=d+b
        I=i+X;J=j+Y
        def direct(c,h,w,z,p):
            return mp.beta(c,h+f-p)*mp.beta(h,f)*mp.beta(w,z)*mp.hyper([p,f,w],[f+h,w+z],1)
        res=mp.mpf(0)
        for g,l,r in ((0,L,R),(1,R,L)):
            for p in range(1,l+1):
                k=comb(l-p+r-1,l-p)if r else int(l==p)
                if k:res+=k*(direct(C,A,J,I,p)if g else direct(A,C,I,J,p))
        def val(P):return sum(mp.mpf(str(x))*b**j for j,x in enumerate(P.coeffs()))
        alt=0
        for g,q in enumerate(xloop(sw,a,f,d,L,R,i,j)):
            if not q:continue
            v=b**q.v*(val(q.x)+delta*val(q.y)+delta**2*val(q.w))
            x,y=(Y,X)if g==2 else (X,Y)
            if g:
                y+=b
                v*=mp.hyper([b,b,x],[1+b,x+y],1)
            alt+=v*mp.gamma(1+x)*mp.gamma(1+y)/mp.gamma(1+x+y)
        alt*=mp.gamma(1+b)**2/mp.gamma(1+2*b)
        return abs(alt/(res*delta)-1)
    old=mp.dps
    errs=[point(*k)for k in ((0,3,2,2,1,0,3,3),(1,3,2,3,0,2,3,4),(0,4,3,3,2,1,3,4))]
    mp.dps=old
    assert max(errs)<mp.mpf('1e-13'),errs
    return list(map(str,errs))

def cross():
    doc=read(results/'v20backm2_D.json')
    T={(c,n,d,j):sp.sympify(v)for c,n,d,j,v in doc['terms']}
    assert not any(v for (c,n,d,j),v in T.items()if n<=-2)
    G=read(results/'v20backrad_high_rvtop3.json')
    def t(c,n,j):return -T.get((c,n,-2,j-2),0)/sp.Integer(2)
    count=0
    for i,c in enumerate(colors):
        for j in range(-3,1):
            p=t(i,-1,j)
            q=sp.expand(t(i,0,j)+2*p+3*t(i,-1,j-1))
            for name,v in (('lp',p),('nlp',q)):
                w=sp.sympify(G[c][name][j+3])
                assert sp.expand(v-w)==0,(c,name,j,v,w)
                count+=1
    return count
def alternate():
    def take(s):
        d=read(results/f'v20backm2_D{s}.json')
        assert d['n_lanes']==759
        assert all(n>=-1 for c,n,r,j,v in d['terms'])
        return {(c,n,j):sp.sympify(v)for c,n,r,j,v in d['terms']if r==-2}
    A=take('');B=take('_odd')
    assert A and A.keys()==B.keys()
    assert all(sp.expand(v+B[k])==0 for k,v in A.items())
    return len(A)
if __name__=='__main__':
    stats={}
    if 'quick'not in sys.argv:
        stats['taylor_exact']=taylor()
        stats['euler_relative']=num()
    if 'local'not in sys.argv:
        stats['rvtop3_exact']=cross()
        stats['opposite_double_poles']=alternate()
        stats['source_sha256']=sha256((results/'v20backm2_D.json').read_bytes()).hexdigest()
    print(stats,flush=True)
    if not sys.argv[1:]:write(results/'v20backm2_D_check.json',stats)
