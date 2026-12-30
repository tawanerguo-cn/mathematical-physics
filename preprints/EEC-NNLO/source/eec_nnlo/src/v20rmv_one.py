"""A complete z-series for a subset of RV families with a one-scale loop.
No truncation at finite order in b is made before all coefficients are added.
"""
from v20rmv import *
from v20kernel import family,colors,routes
from v20rvjet_rat import R,Q,b,gamma,reg,norm,combine,s,prod
from math import comb,factorial
from mpmath import mp
def selected():
    V=defaultdict(list)
    for g,i,k,j,*args in lanes():V[g].append((k,j))
    for g,(E,N,T)in enumerate(routes('RV')):
        if len(V[g])!=1 or V[g][0][0]!=0:continue
        if len(N)>3 or len(N)==3 and ((N[-1]^N[1]).bit_count()!=1 or N[1].bit_count()!=1):continue
        if set(E)&{7,11}or {13,14}<=set(E+[N[-1]]):continue
        if N[-1] not in (3,5,6,9,10,12,13,14):continue
        if not any(not set(E+[N[-1]])&set(den)for den in ((5,9),(6,10))):continue
        assert not set(E+[N[-1]])&{6,10,14}
        yield g,V[g][0][1]
def loop_rows(g):
    F=family('RV',g);N=F.M
    acc=defaultdict(R)
    for col,j,S,V,d,q in F.terms():
        assert (d-sum(V))%2==0
        u=len(N)-2-(d-sum(V))//2
        masks=(3,5,9,6,10,12,13)
        A=list(zip((*S,0),[0]*7))
        for i,k in enumerate(masks):
            extra=int(N[-1]==k)
            A[i]=(A[i][0]-F.e.count(k)-extra*u,extra)
        r,t=gamma(((u,-1),(1+V[0]-u,1),(1+V[-1]-u,1)),((len(N)+sum(V)-2*u,2),))
        acc[col,tuple(A),t]+=q*prod(factorial(a)for a in V[1:-1])*b**j*r
    return {k:v for k,v in acc.items()if v}
def add(*xs):return tuple(map(sum,zip(*xs)))
def B(U,V):return gamma((U,V),(add(U,V),))
def lin(p):return p[0]+p[1]*b
def normarg(u):
    return norm()[0],combine(norm()[1],u)
@lru_cache(20000)
def core(A):
    p,q,r,u,v,w,e=A
    assert u[1]==v[1]==0 and min(u[0],v[0])>=0
    X=add((2,2),p,q,r);Y=add((2,2),p,u,v)
    items=[]
    for k in range(u[0],u[0]+v[0]+1):
        for d in range(k//2+1):
            cos2=R(1)
            for j in range(d):cos2*=Q(2*j+1,2)/(j+1+b)
            for a in range(k-2*d+1):
                # a = power of (1-Z)*t; c = power of Z*(1-t)
                c=k-2*d-a;Q0=c+d
                weight=(-1)**(k-u[0])*comb(v[0],k-u[0])*comb(k,2*d)*4**d*comb(k-2*d,a)
                ang,ga=B(add(q,(1+a+d,1)),add(r,(1+c+d,1)))
                M=add(w,(Q0,1));J=u[0]+v[0]-k
                for j in range(J+1):
                    U=add(X,(1+j,0))
                    W=add(Y,(1,0))
                    F=add(U,M,e,(1,0))
                    E=(U[0]+k-q[0]-r[0],U[1]-q[1]-r[1])
                    H=add(F,W)
                    v1,g1=B(U,add(M,(1,0)));v2,g2=B(W,F)
                    coef=weight*comb(J,j)*(-1)**j*cos2*ang*v1*v2
                    if coef:items.append((p[1]+1,p[0]+Q0+j,k-Q0,combine(ga,g1,g2),E,W,H,coef))
    return items
def expand(g,N=5):
    raw=loop_rows(g)
    seeds=defaultdict(R)
    for (col,A,t),v in raw.items():
        a,l=normarg(t)
        for m,i,d,gg,x,y,z,w in core(A):
            key=col,m,i,d,combine(l,gg),x,y,z
            seeds[key]+=a*v*w
    out=defaultdict(R)
    for (col,m,i,d,gg,x,y,z),w in seeds.items():
        if not w:continue
        # phi=(1-z)^(d+b) 2F1(x,y;z0;z), using its second-order ODE.
        A,B,C,D=lin(x),lin(y),lin(z),d+b
        cur=w;pre=R(0)
        for n in range(N-i+1):
            out[col,m,i+n,gg]+=cur
            if n==N-i:break
            nxt=(cur*((n+A)*(n+B)+n*(n-1+C)-D*(2*n+C))-pre*((n-1+A-D)*(n-1+B-D)))/((n+1)*(n+C))
            pre,cur=cur,nxt
    return {k:v for k,v in out.items()if v},len(raw),len(seeds)
def sums(groups,N):
    total=defaultdict(R);rows=[]
    for i,g in enumerate(groups):
        data,n,j=expand(g,N)
        print(i,g,n,j,len(data),flush=True)
        rows.append(dict(group=g,loop=n,keys=j,coefficients=len(data)))
        for k,v in data.items():total[k]+=v
    return {k:v for k,v in total.items()if v},rows
def laurent(data,J=0):
    tab=defaultdict(lambda:s.S.Zero)
    for (c,m,n,l),v in data.items():
        for j,q in v.series(J).items():
            for h,w in enumerate(reg(l)[:J-j+1]):tab[colors[c],m,n,j+h]+=q*w
    return {k:s.expand(v)for k,v in tab.items()if v}
def packed(v):
    c=next(q for q in v.v.coeffs()if q)
    return [list(map(str,(p/c).coeffs()))for p in (v.u,v.v)]
def full(groups,N,tag):
    T,G=sums(groups,N)
    Y=laurent(T)
    for r in Y:assert r[2]>=-1
    out=dict(scope='Bare RV. Coefficient in z^(n+m*b) in dz, before UV. Listed groups only, no prefactor remains.',
             powers='b=-epsilon, columns color,m,n,power,coefficient',
             groups=G,endpoint=N,
             terms=[[*r,str(v)]for r,v in sorted(Y.items())if v],
             gamma_keys=[[*r,list(t),*packed(v)]for (*r,t),v in sorted(T.items())])
    (results/f'v20rmv_one{tag}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    if '--small'in sys.argv:out=full([6,85],5,'_small')
    else:out=full([g for g,m in selected()],5,'')
    print('rows',len(out['terms']),out['terms'][:8])
