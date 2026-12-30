"""Insertions for 243 and 335. Keep the pole D common to the two q0 endpoints."""
from v20rb14_reduce import *

@cache
def shellD(i,s,d0):
    R=Ring.get(tuple('zEadwWUTLqOJ'))
    z,E,a,d,w,W,U,T,L0,q,O,J=R.gens()
    x=1-L0
    A=O+w*(U+a)+W*d
    B=1+w*T+W*z
    J0=J*(1-E)
    K=W*z*(A-x)+x*w*W*J*(U+a-d)*((T-z)*(1-E)-T)
    if i<2:
        vec=[(1,0,1,1,0,q*(B if i==0 else A))]
    else:
        u,v,sgn=(w,W,1)if i==2 else(W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J0),
             (1,1,1,0,0,-u*(A-q+sgn*v*q*(U+a-d)*J0)*(B-q+sgn*v*q*(T-z)*J0))]
    def cut(P):return R.from_dict({k:v for k,v in P.terms()if k[0]<=s and k[1]<=d0})
    K=cut(K)
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(s+d0+1):
            if not p:break
            for m,v in p.terms():
                rz,l,pa,pd,pw,pW,pU,pT,pL,pq,b,c=map(int,m)
                if rz!=s or l>d0:continue
                f=v*(-1)**(n+s+l)*factorial(s)*factorial(d0)
                f/=factorial(n)*factorial(d0-l)
                out.append((j+n,al,ext,inv,hp,pa,pd,pw,pW,pU,pT,pL,pq,l,d0+c-b,f))
            p=cut(p*K)
    return out

@cache
def termsD(e,m):
    m=list(map(int,m))
    if 14 in e:
        for i,j in ((1,4),(2,5),(3,6)):m[i],m[j]=m[j],m[i]
        e=(6,7,9,13,15,15)
    if m[4]:
        m[4]-=1
        return [(((2,*q),t,v),w)for (q,t,v),w in terms9(tuple(k for k in e if k!=6),tuple(m))]
    i=e.count(5)-m[1];j=e.count(9)-m[2]
    f=-m[0];s,d0=m[5],m[7]
    assert f+i+j+3-s-d0==1,(e,m)
    k,=[k for k,a in enumerate((3,6,8,9))if m[a]]
    out=defaultdict(Q)
    for p,al,ext,inv,hp,pa,pd,pw,pW,pU,pT,pL,pq,l,H,fac in shellD(k,s,d0):
        v=fac*mult(i,pa)*mult(j,pd)
        if not v:continue
        I=i+pa;J=j+pd
        p=p-f-I-J
        A=pw-I-2-pU-pT
        B=pW-J
        power=(-f,pL+pU+pT+2-p-I-J,pq,al,ext,inv)
        for z in range(1,pU+2):
            w=v*Q(factorial(pU),factorial(pU+1-z))
            for end in ((0,1)if z==pU+1 else(1,)):
                wt=(end,p-z,I,J,pT+1+end*(pU+1-z),A,B,H+p-z,z)
                out[wt,power,(hp,l,d0)]+=(-w if end else w)
    return [(k,v)for k,v in out.items()if v]

def tableD(T):
    out=defaultdict(lambda:defaultdict(Q))
    for idx,e,tr in T:
        for c,n,m,p,d in tr:
            for sig,w in termsD(e,m):out[sig][idx,colors[c],n]+=w*Q(p,d)
    return {k:{r:v for r,v in t.items()if v}for k,t in out.items()if any(t.values())}

def initial(T,verbose=True):
    st=time.monotonic()
    tag,off,j0,raw=prepare_raw(T,tableD)
    termsD.cache_clear();shellD.cache_clear()
    qm=[q for q in raw if q[0]!=2]
    p0=min(q[1]for q in qm);ell=max(q[-1]for q in qm)
    V=defaultdict(zero);E=defaultdict(zero);Y=defaultdict(zero)
    for q,w in raw.items():
        if q[0]==2:
            V[q[1:]]+=w*l**(ell-1)
            continue
        m,p,i,j,n,a,b,d,k=q
        Y[q]+=w*l**(ell-k)*H(2,1+p0,p-p0)
    if verbose:print('start',len(V),len(Y),[(min(z),max(z))for z in zip(*Y)],time.monotonic()-st,flush=True)
    j0-=ell-1
    # (1+r) d_r D=D-L e, (1+r) d_r g=g-e.
    for k in range(ell,1,-1):
        for q in list(Y):
            if q[-1]!=k:continue
            m,p,i,j,n,a,b,d,_=q
            w=Y.pop(q)*Q(1,k-1)
            P=m*(eta+p)+i
            Y[m,p,i,j+1,n,a,b,d,k-1]+=w*(h+a+P+k-1)
            Y[m,p,i,j+1,n,a+1,b-1,d,k-1]-=w*(h+b-1)
            Y[m,p,i+1,j,n,a,b,d,k-1]-=w*P
    R=defaultdict(zero)
    for (m,p,i,j,n,a,b,d,k),w in clean(Y).items():
        if i<0:
            for u in range(-i+1):
                for z in range(u+1):
                    R[m,p,0,j,n+u,a-z,b+z,d+z]+=w*xx**z*comb(-i,u)*comb(u,z)
        else:R[m,p,i,j,n,a,b,d]+=w
    R=clean(R)
    Y=defaultdict(zero)
    for (m,p,i,j,n,a,b,d),w in R.items():
        if j<0 and m:
            for u in range(-j+1):
                for z in range(u+1):
                    Y[m,p,i,0,n+u,a,b,d+z]+=w*(-xx)**z*comb(-j,u)*comb(u,z)
        else:Y[m,p,i,j,n,a,b,d]+=w
    Y=clean(Y)
    if verbose:print('single',len(Y),sum(len(v)for v in Y.values()),time.monotonic()-st,flush=True)
    R=defaultdict(zero)
    V1=defaultdict(zero)
    for (m,p,i,j,n,a,b,d),w in Y.items():
        # D terms are f^i times either e^(-P-i-j) or (fg)^(-P-i-j).
        R[m,p+i+j,i,n,a,b,d]+=w
        if not m:
            for t in range(1,i+1):
                for r in range(i-t+1):
                    E[p+i+j+1-t,t,n+1+r,a,b,d+1+r]-=w*comb(i-t,r)*l**r
        else:
            for t in range(1,j+1):
                V1[p+t,p+t+i,n+1,a,b,d+1,j-t+1]+=w
    R=clean(R)
    if verbose:
        for q in (R,V1,E):print(len(q),sum(len(v)for v in q.values()),[(min(z),max(z))for z in zip(*q)],flush=True)
    return (tag,off,j0,p0),R,V,clean(V1),clean(E)

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(243,335)
    T=data_extra(ids)
    t=initial(T)

