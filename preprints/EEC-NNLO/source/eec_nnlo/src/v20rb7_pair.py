"""The equal-corner 5,6 pair in shapes 230 and 234."""
from v20rb7_twin import *
from v20rb7_more import build

@lru_cache(None)
def equal_shell(c,zz,t):
    ring=Ring.get(tuple('zEadywWrxq'))
    z,E,a,d,y,w,W,r,x,q=ring.gens()
    A=1+w*a+W*d
    B0=1+w*y+W*z
    Q0=1-w*r
    K=(W*z*(1-x)+W*W*d*z+w*W*a*z-x*w*W*(a*z-d*z)
      -x*w*W*E*(r+a-d)*(r+y-z))
    J=1-E
    if c<2:
        vec=[(1,0,1,1,0,q*(B0 if c==0 else A))]
    else:
        u,v,sgn=(w,W,1)if c==2 else (W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J),
             (1,1,1,0,0,-u*(A-q*Q0+sgn*v*q*(r+a-d)*J)*(B0-q*Q0+sgn*v*q*(r+y-z)*J))]
    def cut(P):
        return ring.from_dict({p:z for p,z in P.terms()if p[0]<=zz and p[1]<=t})
    K=cut(K)
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(zz+t+1):
            if not p:break
            for m,v in p.terms():
                rz,l,pa,pd,py,pw,pW,pm,px,pq=map(int,m)
                if rz!=zz:continue
                f=v*(-1)**(n+zz+l)*factorial(zz)*factorial(t)
                f/=factorial(n)*factorial(t-l)
                out.append((j+n,al,ext,inv,hp,pa,pd,py,pw,pW,pm,px,pq,l,f))
            if n<zz+t:p=cut(p*K)
    return out

@lru_cache(None)
def equal_terms(e,m):
    m=tuple(map(int,m))
    f=e.count(3)-m[0];i=e.count(5)-m[1];j=e.count(9)-m[2];y=e.count(6)-m[4]
    zz,t=m[5],m[7]
    g=e.count(7)
    assert f+i+j+y+g-zz-t==1 and g in (1,2)
    c,=[k for k,a in enumerate((3,6,8,9))if m[a]]
    v=1-g-2*f-i-j-y+zz+int(c<2)
    out=defaultdict(Q)
    for k,al,ext,inv,hp,pa,pd,py,pw,pW,M,px,pq,l,fac in equal_shell(c,zz,t):
        w=fac*mult(i,pa)*mult(j,pd)*mult(y,py)
        if not w:continue
        I=i+pa;J=j+pd;Y=y+py
        p=k-f;n=g+M;a=pw-I-Y-n;d=pW-J
        # Integral over Q=(1-r), with r^(n-1) expanded at r=1.
        for u in range(n):
            sig=(p,I,J,Y,v+u,a,d)
            out[sig,(px-f+pq,-p,al-pq,ext,inv),(hp,l,t)]+=w*comb(n-1,u)*(-1)**u
    return [(key,z)for key,z in out.items()if z]

def equal_table(T):
    tab=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        assert not set(e)-{3,5,6,7,9,15}
        for c,n,m,z,d in rows:
            for key,v in equal_terms(e,m):tab[key][idx,colors[c],n]+=Q(z,d)*v
    return {k:{q:v for q,v in w.items()if v}for k,w in tab.items()if any(w.values())}

if __name__=='__main__':
    table=equal_table(inputs((230,234)))
    sigs={k for k,t,u in table}
    print('size',len(table),len(sigs))
    print('ranges',[(min(v),max(v))for v in zip(*sigs)])
    print('hyper',Counter(k[:4]for k in sigs).most_common(8))
    print('distinct',len({k[:5]for k in sigs}),len({k[:4]for k in sigs}))
