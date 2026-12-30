"""Scaled two-triple sector R=1-U/(1+wU+WV), S=1-V/(1+wU+WV)."""
from v20rb7_solve import *
from v20rb9_fast import moment
from v20rb7_angles import outer_fast
from math import prod

def inputs(ids=(4,123)):
    return [(i,e,T) for i,e,T in read() if i in ids]

@lru_cache(None)
def bridge2(i,r,s,t):
    ring=Ring.get(tuple('yzEadwWRSXq'))
    y,z,E,a,d,w,W,U,V,x,q=ring.gens()
    A=1+w*a+W*d
    J=1-E
    Q0=w*U+W*V
    B0=1+w*y+W*z
    D=V-U
    # Subtract the part present when y=z=E=0.
    K=(w*y*(1-x*U)+W*z*(1-x*V)+(A-1)*(B0-1)+x*w*W*(a-d)*(y-z)
       -x*w*W*E*(D+a-d)*(D+y-z))
    if i<2:
        vec=[(1,0,1,1,0,q*(B0 if i==0 else A))]
    else:
        u,v,sgn=(w,W,1)if i==2 else (W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J),
             (1,1,1,0,0,-u*(A-q*Q0+sgn*v*q*(D+a-d)*J)*(B0-q*Q0+sgn*v*q*(D+y-z)*J))]
    out=[]
    # Truncate the three formal sources at each multiplication.
    def cut(P):
        return ring.from_dict({p:g for p,g in P.terms()if p[0]<=r and p[1]<=s and p[2]<=t})
    K=cut(K)
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(r+s+t+1):
            if not p:break
            for m,v in p.terms():
                ry,rz,l,pa,pd,pw,pW,pm,pn,px,pq=map(int,m)
                if (ry,rz)!=(r,s) or l>t:continue
                f=v*(-1)**(n+r+s+l)*factorial(r)*factorial(s)*factorial(t)
                f/=factorial(n)*factorial(t-l)
                out.append((j+n,al,ext,inv,hp,pa,pd,pw,pW,pm,pn,px,pq,l,f))
            if n<r+s+t:p=cut(p*K)
    return out

@lru_cache(None)
def terms2(e,m):
    m=tuple(map(int,m))
    f=e.count(3)-m[0];i=e.count(5)-m[1];j=e.count(9)-m[2]
    assert e.count(7)==e.count(11)==1 and set(e)<={3,5,7,9,11,15}
    r,s,d0=m[4],m[5],m[7]
    assert f+i+j-r-s-d0==-1
    c,=[k for k,a in enumerate((3,6,8,9)) if m[a]]
    v=-1-2*f-i-j+r+s+int(c<2)
    out=defaultdict(Q)
    for k,al,ext,inv,hp,pa,pd,pw,pW,M,N,px,pq,l,fac in bridge2(c,r,s,d0):
        w=fac*mult(i,pa)*mult(j,pd)
        if not w:continue
        I=i+pa;J=j+pd
        P=k-f-I-J
        for b1 in range(max(0,-I)+1):
            for b2 in range(max(0,-J)+1):
                a=w*comb(max(0,-I),b1)*comb(max(0,-J),b2)*(-1)**(b1+b2)
                spec=(P,v,pw-I,pW-J,M+b1,N+b2,max(0,I),max(0,J))
                p=(px+b1+b2-f,pq,al,ext,inv)
                out[spec,p,(hp,l,d0)]+=a
    return [(k,v)for k,v in out.items()if v]

def compile2(T):
    tab=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        for c,n,m,g,d in rows:
            for key,v in terms2(e,m):tab[key][idx,colors[c],n]+=Q(g,d)*v
    return {k:{r:v for r,v in t.items() if v}for k,t in tab.items() if any(t.values())}

def raw_weights(tab,h):
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    powb=[(h-1)**i for i in range(6)]
    @lru_cache(None)
    def coef(p,hp,l,d):
        return mult(2*h+1,p)*h**hp*mult(h+l,d-l)
    for (spec,sig,(hp,l,d)),terms in tab.items():
        c=coef(spec[0],hp,l,d)
        t=out[spec,sig]
        for (idx,col,n),v in terms.items():t[idx,col]+=v*c*powb[n]
    return out

def to_face(p,v,a,d,m,n):
    # S=1 (and R=1), gamma=w(1-R).
    for aa,dd,r in ((a,d,m),(d,a,n)):
        for k in range(r+1):
            yield (p,k+1,aa-k-1,aa+dd-k-1,v+k),comb(r,k)*(-1)**k

def boundary_sys(h,N,specs):
    kernels=set(k for p,v,a,d,m,n in specs for k,w in to_face(p,v,a,d,m,n))
    lo=min(k[0]for k in kernels),1,min(k[2]for k in kernels),max(k[3]for k in kernels),max(k[4]for k in kernels)
    base=master(h,lo,N)
    reduce=contig(h,lo,base)
    @lru_cache(None)
    def face(p,v,a,d,m,n):
        out=defaultdict(lambda:C(0))
        for sig,scale in to_face(p,v,a,d,m,n):
            _,k,w,l,T=sig
            fac=scale*mult(h,w)*mult(h,l-w)/mult(2*h,l)*factorial(k-1)/mult(4*h+v+1,k)
            for (j,i),q in reduce(*sig).items():
                out[j-p,i]+=fac*q
        return dict(out)
    return base,face

def insert_map(O,power,W,keys,offset):
    # W is a matrix multiplying x^power[0] L^power[1] alpha^power[2] (1-s)^power[3].
    x0,j,al,s=power
    for n in range(x0-offset+1):
        row=O[j+n,0,al,s,0]
        c=comb(x0-offset,n)*(-1)**n
        for k,r in enumerate(W.tolist()):
            for i,w in enumerate(r):
                if w:row[keys[k],i]+=c*w

def project_core(tab,h,N):
    W=raw_weights(tab,h)
    keys=sorted({k for row in W.values()for k in row})
    specs={k[:6]for k,p in W}
    base,face=boundary_sys(h,N,specs)
    all0=defaultdict(lambda:defaultdict(lambda:C(0)))
    for ((p,v,a,d,m,n,I,J),(x0,q,al,s,inv)),row in W.items():
        assert not I and not J
        deg=v+m+n+2
        for (j,i),z in face(p,v,a,d,m,n).items():
            for r0 in range(inv+1):
                line=all0[deg,j,x0+q,al-q+r0,s]
                for key,w in row.items():
                    line[key,i]+=z*w*((-1)**r0)/2
    for pi in (0,1):
        if not any(k[0]%2==pi for k in all0):continue
        j0=min(k[1]for k in all0 if k[0]%2==pi)
        data=defaultdict(lambda:Mat(len(keys),3))
        for (deg,j,x0,al,s),row in all0.items():
            if deg%2!=pi:continue
            k=deg//2
            M=Mat(len(keys),3)
            for (key,i),w in row.items():M[keys.index(key),i]=w
            for n in range(j-j0+1):
                data[k+n,x0-k,(al,s)]+=M*((-1)**n*comb(j-j0,n))
        F,Y=moment(base.wt(0,j0-2*h-1),2*h+C(pi)/2,data,N)
        offset=min(k[0]for k in Y)
        G=defaultdict(lambda:defaultdict(lambda:C(0)))
        for (j,t,(al,s)),M in Y.items():insert_map(G,(j,t,al,s),M,keys,offset)
        yield F.wt(0,2*h+1),G,offset

def transfer2(h,table,N,angles=('0.5',),shift='1e-18',reg='1e-20'):
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for F,G,offset in project_core(table,h,N):
        Z=outer_fast(F,G,offset,h,N,angles,shift,reg)
        for key,row in Z.items():
            for z,v in row.items():out[key][z]+=v
    return out

if __name__=='__main__':
    from v20master_rr import collect,evaluate
    import sys
    ctx.prec=435
    h=C('1.043')
    T=inputs(tuple(map(int,sys.argv[1:]))or(123,))
    now=time.monotonic()
    tab=compile2(T)
    print('compiled',len(tab),time.monotonic()-now,Counter(k[0][-2:]for k in tab),flush=True)
    ans=transfer2(h,tab,170,('0.5','M1'),'1e-13','1e-12')
    print('transfer',time.monotonic()-now,flush=True)
    ref=evaluate(collect(T),h-1,140)
    for key,row in ans.items():print(key,row['0.5'].str(14),(row['M1']/ref[key][1]-1).str(8),flush=True)

