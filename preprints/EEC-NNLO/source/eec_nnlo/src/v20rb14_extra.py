"""Opposite spectator denominator for 7+13 (83,497 after exchanging 2,3, and 302)."""
from v20rb14_exact import *
from v20rb14_system import fundamental
from v20rb7_lower import plus
from v20master_anti import read
from v20rv_fuchs import gauss
import json

def data_extra(ids=(83,302,497)):
    return [(i,e,T)for i,e,T in read()if i in ids]

@cache
def bridge9(i,s,t,d0):
    R=Ring.get(tuple('yzEadwWULqOJ'))
    y,z,E,a,d,w,W,U,L0,q,O,J=R.gens()
    x=1-L0
    A=O+w*(U+a)+W*d
    B=1+w*(U+y)+W*z
    R0=J*(1-E)
    K=(w*y+W*z)*(A-x)+x*w*W*J*((U+a-d)*(U+y-z)*(1-E)-(U+a-d)*U)
    if i<2:
        vec=[(1,0,1,1,0,q*(B if i==0 else A))]
    else:
        u,v,sgn=(w,W,1)if i==2 else(W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*R0),
             (1,1,1,0,0,-u*(A-q+sgn*v*q*(U+a-d)*R0)*(B-q+sgn*v*q*(U+y-z)*R0))]
    def cut(P):return R.from_dict({k:v for k,v in P.terms()if k[0]<=s and k[1]<=t and k[2]<=d0})
    K=cut(K)
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(s+t+d0+1):
            if not p:break
            for m,v in p.terms():
                ry,rz,l,pa,pd,pw,pW,pU,pL,pq,b,c=map(int,m)
                if (ry,rz)!=(s,t)or l>d0:continue
                f=v*(-1)**(n+s+t+l)*factorial(s)*factorial(t)*factorial(d0)
                f/=factorial(n)*factorial(d0-l)
                out.append((j+n,al,ext,inv,hp,pa,pd,pw,pW,pU,pL,pq,l,d0+c-b,f))
            p=cut(p*K)
    return out

@cache
def terms9(e,m):
    m=list(map(int,m))
    if 11 in e:
        for i,j in [(1,2),(4,5),(8,9)]:m[i],m[j]=m[j],m[i]
        i=-m[1];j=1-m[2]
    else:i=e.count(5)-m[1];j=e.count(9)-m[2]
    f=e.count(3)-m[0];s,t,d0=m[4],m[5],m[7]
    assert f+i+j+2-s-t-d0==1
    k,=[k for k,a in enumerate((3,6,8,9))if m[a]]
    out=defaultdict(Q)
    for p,al,ext,inv,hp,pa,pd,pw,pW,pU,pL,pq,l,H,fac in bridge9(k,s,t,d0):
        v=fac*mult(i,pa)*mult(j,pd)
        if not v:continue
        I=i+pa;J=j+pd
        P=p-f-J;K=P-I
        n=1+pU;A=pw-I-n;B=pW-J
        wt=(K,P,n,A,B,H+K,J)
        power=(-f,pL+n-P-J,pq,al,ext,inv)
        out[wt,power,(hp,l,d0)]+=v
    return [(k,v)for k,v in out.items()if v]

def table9(T):
    out=defaultdict(lambda:defaultdict(Q))
    for idx,e,tr in T:
        for c,n,m,p,d in tr:
            for sig,w in terms9(e,m):out[sig][idx,colors[c],n]+=w*Q(p,d)
    return {k:{r:v for r,v in t.items()if v}for k,t in out.items()if any(t.values())}

def polar(h,key,N):
    k,p,n,a,b,d0=key
    assert n==1
    K,P,n,A,D,d=parameters(h,key)
    F=fundamental(h,key,N)
    # Y=J_e(K), Z=J_e(K-1). J and UJ in the bottom system have an extra L.
    A0=Mat(8,8);B0=Mat(8,8)
    for i in range(6):
        for j in range(6):
            A0[i,j]=F.A[i,j];B0[i,j]=F.B[i,j]
    A0[6,6]=-P;B0[6,6]=K-1+P
    B0[6,7]=1-P-K
    A0[6,3]=P-1;B0[6,3]=1-P
    A0[6,4]=-1;B0[6,4]=1
    A0[7,6]=1-K;B0[7,6]=K-1
    A0[7,7]=K-1-d;B0[7,7]=1-K
    R=face_seed(h,key)
    A0[7,0]=R;A0[7,1]=R/(K+P);B0[7,0]=-R;B0[7,1]=-R/(K+P)
    v=Mat(8,1)
    def regular(k,s):
        T=k+P+1
        y=B(A,D)/B(h,h) if s.is_zero() else (-A).gamma()*(P+A).gamma()*P.rgamma()/B(h,h)
        return y*B(1+s,T-1)*gauss(k,1+s,T+s).beta(1,d+s,N)
    # Propagate the two physical branches through the triangular extension.
    for branch,sig in enumerate((C(0),A)):
        q=C(1)if not branch else ((-A).gamma()*(P+A).gamma()*P.rgamma()*(1+A).gamma()
                *(K+P).gamma()*(K+P+A).rgamma()/B(A,D))
        phi=R*q
        g=q*(K+P)/(K+P+sig)
        J=phi*gauss(K,1+sig,K+P+sig).beta(1,d+sig,N)
        U=phi-(d+sig)*J
        W=-K*(1+sig)*phi/(K+P+sig)-(d+sig)*U
        V=Mat([[g],[sig*g],[sig**2*g],[J],[U],[W],[regular(K,sig)],[regular(K-1,sig)]])
        assert all(abs(t)<R0('1e-27')for t in ((A0-eye(8)*sig)*V).entries()),(A0-eye(8)*sig)*V
        V*=half**sig;v+=V
        for i in range(1,2*N):
            V=(((i+sig)*eye(8)-A0).solve((((i-1+sig)*eye(8)-A0-B0)*V)/2)).mid()
            v+=V
    return Sys(A0,B0,v)

if __name__=='__main__':
    import sys
    T=data_extra(tuple(map(int,sys.argv[1:]))or(497,))
    st=time.monotonic();tab=table9(T)
    print(len(tab),len(set(q for q,s,w in tab)),time.monotonic()-st,flush=True)
    print([(min(v),max(v))for v in zip(*(k for k,s,w in tab))])
    ctx.prec=400
    h=C('1.043')
    v=polar(h,(0,0,1,-1,0,0),180)
    print(v.v.str(12),flush=True)
