"""Quartet triple masses 7 and 13, single-side edges 3 and 5. Exact source algebra."""
from v20rb7 import *
from v20rv_fuchs import gauss,eye,blocks,stack
from v20rb9_fast import outer_fast
from v20rb7_solve import contig,master
from v20rb7_lower import plus

IDS=(54,138,179,379)
def data(ids=IDS):
    return [(i,e,T)for i,e,T in read()if i in ids]

@lru_cache(None)
def bridge14(i,r,s,t,d0):
    ring=Ring.get(tuple('dyzEawWULqOJ'))
    d,y,z,E,a,w,W,U,L,q,O,J=ring.gens()
    x=1-L
    A=O+w*(U+a)+W*d
    B=1+w*(U+y)+W*z
    R=J*(1-E)
    K=W*d*(L+w*U)+(w*y+W*z)*(A-x)+x*w*W*J*((U+a-d)*(U+y-z)*(1-E)-(U+a)*U)
    if i<2:
        vec=[(1,0,1,1,0,q*(B if i==0 else A))]
    else:
        u,v,sgn=(w,W,1)if i==2 else (W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*R),
             (1,1,1,0,0,-u*(A-q+sgn*v*q*(U+a-d)*R)*(B-q+sgn*v*q*(U+y-z)*R))]
    def cut(P):
        return ring.from_dict({k:v for k,v in P.terms()if k[0]<=r and k[1]<=s and k[2]<=t and k[3]<=d0})
    K=cut(K)
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(r+s+t+d0+1):
            if not p:break
            for m,v in p.terms():
                rd,ry,rz,l,pa,pw,pW,pU,pL,pq,b,c=map(int,m)
                if (rd,ry,rz)!=(r,s,t)or l>d0:continue
                f=v*(-1)**(n+r+s+t+l)*factorial(r)*factorial(s)*factorial(t)*factorial(d0)
                f/=factorial(n)*factorial(d0-l)
                out.append((j+n,al,ext,inv,hp,pa,pw,pW,pU,pL,pq,l,d0+c-b,f))
            p=cut(p*K)
    return out

@lru_cache(None)
def terms14(e,m):
    m=tuple(map(int,m))
    f=e.count(3)-m[0];i=e.count(5)-m[1]
    r,s,t,d0=m[2],m[4],m[5],m[7]
    assert f+i+2-r-s-t-d0==1
    k,=[k for k,a in enumerate((3,6,8,9))if m[a]]
    out=defaultdict(Q)
    for p,al,ext,inv,hp,pa,pw,pW,pU,pL,pq,l,H,fac in bridge14(k,r,s,t,d0):
        v=fac*mult(i,pa)
        if not v:continue
        I=i+pa
        P=p-f;K=P-I
        n=1+pU
        A=pw-I-n
        D=H+K
        wt=(K,P,n,A,pW,D)
        power=(-f,pL+n-P,pq,al,ext,inv)
        out[wt,power,(hp,l,d0)]+=v
    return [(k,v)for k,v in out.items()if v]

def compile14(entries):
    tab=defaultdict(lambda:defaultdict(Q))
    for idx,e,T in entries:
        for c,n,m,p,d in T:
            for sig,w in terms14(e,m):
                tab[sig][idx,colors[c],n]+=w*Q(p,d)
    return {k:{r:v for r,v in t.items()if v}for k,t in tab.items()if any(t.values())}

def limits14(tab):
    weights=sorted({k for k,y,r in tab})
    d0=min(k[5]for k in weights)
    k0=min(k[0]-k[5]+d0 for k in weights)
    return (k0,min(k[1]-k[2]+1 for k in weights),1,min(k[3]for k in weights),min(k[4]for k in weights),d0)

if __name__=='__main__':
    T=data();st=time.monotonic();tab=compile14(T)
    print(len(tab),len(set(k for k,y,r in tab)),time.monotonic()-st,flush=True)
    print(limits14(tab))
    print([(min(v),max(v))for v in zip(*(k for k,y,r in tab))])
