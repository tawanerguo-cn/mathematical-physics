"""Factorized inside/outside cross pair for one or two copies of mask 7."""
from v20rb7_twin import *
from v20rb7_more import build

@lru_cache(None)
def cross_shell(c,dy,yy,t):
    ring=Ring.get(tuple('dyEazwWrxq'))
    d,y,E,a,z,w,W,r,x,q=ring.gens()
    A=1+w*a+W*d
    B0=1+w*y+W*z
    Q0=1-w*r
    # K0=(1+wa)[1-x+xr+(1-w)z(1-x)], where r=U/(1+wU).
    K=(w*y*(1-x+x*r)+W*d*(1-x)+w*w*a*y+W*W*d*z+w*W*d*y+x*w*W*(a*y+d*z-d*y)
      -x*w*W*E*(r+a-d)*(r+y-z))
    J=1-E
    if c<2:
        vec=[(1,0,1,1,0,q*(B0 if c==0 else A))]
    else:
        u,v,sgn=(w,W,1)if c==2 else (W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J),
             (1,1,1,0,0,-u*(A-q*Q0+sgn*v*q*(r+a-d)*J)*(B0-q*Q0+sgn*v*q*(r+y-z)*J))]
    def cut(P):
        return ring.from_dict({p:z for p,z in P.terms()if p[0]<=dy and p[1]<=yy and p[2]<=t})
    K=cut(K)
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(dy+yy+t+1):
            if not p:break
            for m,v in p.terms():
                rd,ry,l,pa,pz,pw,pW,pm,px,pq=map(int,m)
                if (rd,ry)!=(dy,yy):continue
                f=v*(-1)**(n+dy+yy+l)*factorial(dy)*factorial(yy)*factorial(t)
                f/=factorial(n)*factorial(t-l)
                out.append((j+n,al,ext,inv,hp,pa,pz,pw,pW,pm,px,pq,l,f))
            if n<dy+yy+t:p=cut(p*K)
    return out

@lru_cache(None)
def cross_terms(e,m):
    m=tuple(map(int,m))
    f=e.count(3)-m[0];i=e.count(5)-m[1];j=e.count(10)-m[5]
    dy,yy,t=m[2],m[4],m[7]
    g=e.count(7)
    assert f+i+j+g-dy-yy-t==1 and g in (1,2)
    c,=[k for k,a in enumerate((3,6,8,9))if m[a]]
    v=1-g-2*f-i-j+dy+yy+int(c<2)
    out=defaultdict(Q)
    for k,al,ext,inv,hp,pa,pz,pw,pW,M,px,pq,l,fac in cross_shell(c,dy,yy,t):
        w=fac*mult(i,pa)*mult(j,pz)
        if not w:continue
        I=i+pa;J=j+pz
        p=k-f;n=g+M;a=pw-I-n;d=pW-J
        sig=(p-J,n,a,a+d,v+n-1)
        out[sig,(px-f+pq,-p,al-pq,ext,inv),(p,I,J,hp,l,t)]+=w
    return [(key,z)for key,z in out.items()if z]

def cross_table(T):
    tab=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        assert not set(e)-{3,5,7,10,15}
        for c,n,m,z,d in rows:
            for key,v in cross_terms(e,m):tab[key][idx,colors[c],n]+=Q(z,d)*v
    return {k:{q:v for q,v in w.items()if v}for k,w in tab.items()if any(w.values())}

def projection(h,T,N):
    eta=2*h+1
    lim=tuple(a(z) for a,z in zip([min,min,min,max,max],zip(*(k[0]for k in T))))
    offset=min(k[1][0]for k in T)
    base=master(h,lim,N)
    red=contig(h,lim,base)
    @lru_cache(None)
    def weight(sig,q):
        _,n,a,b,V=sig
        p,I,J,hp,l,t=q
        return (mult(eta,p-I)*mult(eta+p,-J)*mult(h+l,t-l)*h**hp
                *mult(h,a)*mult(h,b-a)/mult(2*h,b)*factorial(n-1)/mult(4*h+V+2-n,n))
    rows=defaultdict(lambda:defaultdict(lambda:C(0)))
    powers=[(h-1)**k for k in range(6)]
    for (k,(x,j,a,s,t),q),terms in T.items():
        factor=weight(k,q)
        for m in range(t+1):
            out=rows[k,x,j,a+m,s]
            c=factor*((-1)**m*comb(t,m))
            for (i,col,r),v in terms.items():out[i,col]+=c*v*powers[r]
    from flint import acb_poly as AP
    xx=AP([1,-1]);L=AP([0,1])
    low=min(j for k,x,j,a,s in rows)
    aux=defaultdict(lambda:AP([]))
    @lru_cache(None)
    def monomial(x,j):return xx**(x-offset)*L**(j-low)
    for (k,x,j,a,s),row in rows.items():
        M=monomial(x,j)
        for key,v in row.items():aux[k,a,s,key]+=M*v
    @lru_cache(None)
    def leg(k):
        co=red(*k)
        top=max(j for j,i in co)
        return [AP([co.get((j,i),C(0))for j in range(top+1)])for i in range(3)]
    res=defaultdict(lambda:AP([]))
    for (k,a,s,key),p in aux.items():
        for i,z in enumerate(leg(k)):res[a,s,key,i]+=z*p
    G=defaultdict(dict)
    for (a,s,key,i),p in res.items():
        for j,v in enumerate(p.coeffs()):G[j+low,0,a,s,0][key,i]=v.mid()
    return base,G,offset

def cross(h,tab,N,angles=('0.5',),shift='1e-16',reg='1e-17'):
    base,G,offset=projection(h,tab,N)
    return outer_fast(base,G,offset,h,N,angles,shift,reg)

if __name__=='__main__':
    from v20master_rr import collect,evaluate
    import sys
    ctx.prec=530
    T=inputs(tuple(map(int,sys.argv[1:]))or(341,))
    t=time.monotonic()
    tab=cross_table(T)
    print('compiled',len(tab),time.monotonic()-t,flush=True)
    h=C('1.043').mid()
    ans=cross(h,tab,178,('0.5','M1'),'1e-12','1e-13')
    print('transfer',time.monotonic()-t,flush=True)
    ref=evaluate(collect(T),h-1,148)
    for key,row in ans.items():print(key,row['0.5'].str(14),(row['M1']/ref[key][1]-1).str(9))
