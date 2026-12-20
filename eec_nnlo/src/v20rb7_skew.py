"""The 5,10 pair in a two-triple kernel.  H is the Gauss factor."""
from v20rb7_handoff import *

@lru_cache(None)
def skew_shell(c,r,s,t):
    ring=Ring.get(tuple('dyEazwWRSXq'))
    d,y,E,a,z,w,W,U,V,x,q=ring.gens()
    A=1+w*a+W*d
    J=1-E
    Q0=1-w*U-W*V
    B0=1+w*y+W*z
    D=U-V
    K=(w*y*(1-x+x*U)+W*d*(1-x+x*V)+w*w*a*y+W*W*d*z+w*W*d*y
       +x*w*W*(a*y+d*z-d*y)-x*w*W*E*(D+a-d)*(D+y-z))
    if c<2:
        vec=[(1,0,1,1,0,q*(B0 if c==0 else A))]
    else:
        u,v,sgn=(w,W,1)if c==2 else (W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J),
             (1,1,1,0,0,-u*(A-q*Q0+sgn*v*q*(D+a-d)*J)*(B0-q*Q0+sgn*v*q*(D+y-z)*J))]
    out=[]
    def cut(P):
        return ring.from_dict({p:g for p,g in P.terms()if p[0]<=r and p[1]<=s and p[2]<=t})
    K=cut(K)
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(r+s+t+1):
            if not p:break
            for m,v in p.terms():
                rd,ry,l,pa,pz,pw,pW,pm,pn,px,pq=map(int,m)
                if (rd,ry)!=(r,s) or l>t:continue
                f=v*(-1)**(n+r+s+l)*factorial(r)*factorial(s)*factorial(t)
                f/=factorial(n)*factorial(t-l)
                out.append((j+n,al,ext,inv,hp,pa,pz,pw,pW,pm,pn,px,pq,l,f))
            if n<r+s+t:p=cut(p*K)
    return out

@lru_cache(None)
def skew_terms(e,m):
    m=tuple(map(int,m))
    f=e.count(3)-m[0];i=e.count(5)-m[1];j=e.count(10)-m[5]
    assert e.count(7)==e.count(11)==1 and set(e)<={3,5,7,10,11,15}
    r,s,d0=m[2],m[4],m[7]
    assert f+i+j-r-s-d0==-1
    c,=[k for k,a in enumerate((3,6,8,9)) if m[a]]
    v=-1-2*f-i-j+r+s+int(c<2)
    out=defaultdict(Q)
    for k,al,ext,inv,hp,pa,pz,pw,pW,M,N,px,pq,l,fac in skew_shell(c,r,s,d0):
        w=fac*mult(i,pa)*mult(j,pz)
        if not w:continue
        I=i+pa;J=j+pz
        spec=(k-f,v,pw-I,pW-J,M,N,I,J)
        out[spec,(px-f+pq,al-pq,ext,inv),(hp,l,d0)]+=w
    return [(k,v)for k,v in out.items()if v]

def compile329(T):
    tab=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        for c,n,m,g,d in rows:
            for key,v in skew_terms(e,m):tab[key][idx,colors[c],n]+=Q(g,d)*v
    return {k:{r:v for r,v in t.items() if v}for k,t in tab.items() if any(t.values())}

def Gauss(eta):
    # y=(1-Z)^-1=D_R D_S/(L K), H=2F1(1,1;P;Z)
    @lru_cache(None)
    def hyper(p,i,j):
        if i<j:return hyper(p,j,i)
        P=eta+p
        if j<=0:
            # Z=1-1/y, terminal polynomial.
            c=C(1)
            out=defaultdict(lambda:C(0))
            for r in range(1-j):
                for l in range(r+1):out[0,-l]+=c*comb(r,l)*(-1)**l
                c*=((i+r)*(j+r))/((P+r)*(r+1))
            return dict(out)
        if i==j==1:return {(1,0):C(1)}
        u=i-1
        out=defaultdict(lambda:C(0))
        for (m,k),v in hyper(p,u,j).items():
            c=v/u
            if m:
                out[1,k]+=c*(u-k-1)
                out[1,k+1]+=c*(k+2-P)
                out[0,k+1]+=c*(P-1)
            else:
                out[0,k]+=c*(u-k)
                out[0,k+1]+=c*k
        return {key:z for key,z in out.items()if not z.is_zero()}
    return hyper

if __name__=='__main__':
    t=time.monotonic()
    T=compile329(inputs((329,)))
    print('tab',len(T),time.monotonic()-t)
    positive={k for k,q,u in T if min(k[-2:])>0}
    print('active',len(positive),[(min(v),max(v))for v in zip(*positive)])
    print('degrees',Counter((i,j)for p,v,a,d,m,n,i,j in positive))
    print('threshold',Counter(v+2-2*p+m+n+i+j-2 for p,v,a,d,m,n,i,j in positive))


