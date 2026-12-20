"""One triple mass plus opposite edges in a measured RR quartet."""
from v20master_anti import (read,root,colors,C,R,Q,Ring,ctx,mult,B,Sys,Mat,half,
                            defaultdict,Counter,factorial,comb,lru_cache)

def data():
    return [(i,e,T) for i,e,T in read() if i in (193,451)]

@lru_cache(None)
def bridge(i,r,s,C0):
    ring=Ring.get(tuple('azdywWJqLUE'))
    a,z,d,y,w,W,J,q,L,U,E=ring.gens()
    X=1-L
    A=U+w*a+W*d
    D=1+w*y+W*z
    K=(d*W*(L+W*z+w*X*J*z)+y*w*(U-X+w*a+W*X*J*a)+d*y*w*W*(1-X*J)
       +X*w*W*a*z*E)
    if i<2:
        vec=[(1,0,1,1,0,q*(D if i==0 else A))]
    else:
        u,v,sgn=(w,W,1) if i==2 else (W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J),
             (1,1,1,0,0,-u*(A-q+sgn*v*q*(a-d)*J)*(D-q+sgn*v*q*(y-z)*J))]
    out=[]
    for t,al,s0,inv,hp,poly in vec:
        for n in range(max(0,r+s-2),r+s+C0+1):
            for m,v in (poly*K**n).terms():
                pa,pz,pd,py,b,g,j,u,c,d0,l=map(int,m)
                if pd!=r or py!=s or l>C0:continue
                f=v*((-1)**(n+r+s+l)*factorial(r)*factorial(s)*factorial(C0))/(factorial(n)*factorial(C0-l))
                out.append((t+n,al,s0,inv,hp,pa,pz,b,g,j,u,c,d0,l,f))
    return out

@lru_cache(None)
def terms(e,m):
    m=tuple(map(int,m))
    f=-m[0]
    i=e.count(5)-m[1]
    j=e.count(10)-m[5]
    C0=m[7]
    r=m[2]
    s=m[4]
    assert f+i+j-C0-r-s==0
    k,=[k for k,a in enumerate((3,6,8,9)) if m[a]]
    out=defaultdict(Q)
    for t,al,s0,inv,hp,a,z,b,g,G,u,c,D,l,v in bridge(k,r,s,C0):
        A=i+a
        V=j+z
        coef=mult(i,a)*mult(j,z)*v
        if not coef:continue
        P=t-f
        w1=b-i-a
        w2=g-j-z
        c0=P-A-D+G+C0+l
        wt=(P,A,V,G+l,C0-l,w1,w2,hp)
        for p in range(1-f):
            out[wt,(c-P+V+p,u,al,s0,inv,V,c0)]+=coef*comb(-f,p)*(-1)**p
    return [(k,v) for k,v in out.items() if v]

def compile_one(rows):
    table=defaultdict(lambda:defaultdict(Q))
    for idx,e,T in rows:
        for c,n,m,a,d in T:
            for key,q in terms(e,m):
                table[key][idx,colors[c],n]+=q*Q(a,d)
    return {key:{p:v for p,v in values.items() if v} for key,values in table.items()
            if any(values.values())}

def simplified(table,h):
    G=defaultdict(lambda:defaultdict(lambda:C(0)))
    eta=2*h+1
    @lru_cache(None)
    def coef(wt):
        P,A,V,G,l,w1,w2,hp=wt
        QP=eta+P
        return (mult(eta,P)*mult(h+G,l)*mult(QP,-A)*mult(QP,-V)
                *mult(h,w1)*mult(h,w2)/mult(2*h,w1+w2)*h**hp)
    for (wt,k),v in table.items():
        q=coef(wt)
        for (i,c,n),a in v.items():G[k][i,c]+=q*a*(h-1)**n
    maxc=max(k[-1] for k in G if k[-2]>0)
    @lru_cache(None)
    def shifts(V,s):
        c=3*h+s
        if V<=0:
            return [(j,1,Q(comb(-V,m)*comb(m,j)*(-1)**(m+j))/(c+m)) for m in range(1-V)
                    for j in range(m+1)]
        if V==1:
            ans=[(j,1,Q(comb(m,j)*(-1)**j)/(c+m)) for m in range(maxc-s) for j in range(m+1)]
            m=maxc-s
            return ans+[(j,0,Q(comb(m,j)*(-1)**j)) for j in range(m+1)]
        return [(1-V,1,Q(1,V-1))]+[(j,i,-a*(c+1-V)/(V-1)) for j,i,a in shifts(V-1,s)]
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (p,u,al,s,inv,V,k),W in G.items():
        for j,i,f in shifts(V,k):
            for key,a in W.items():out[p+j,u,al,s,inv][key,i]+=a*f
    return maxc,out

def transfer(h,table,N,angles=('0.5',),shift=None):
    from v20master_anti import outer
    maxc,G=simplified(table,h)
    c=3*h+maxc
    F=half.hypgeom_2f1(1,c,c+1)/c
    base=Sys(Mat([[-c,1],[0,0]]),Mat([[0,-1],[0,0]]),Mat([[F],[1]]))
    return outer(base,G,0,h,N,angles,shift)

if __name__=='__main__':
    import time
    start=time.monotonic()
    ctx.prec=168
    T=compile_one(data())
    maxc,G=simplified(T,C('1.043'))
    print(len(T),len(G),maxc,time.monotonic()-start)
    print(Counter(k[0]for k in G),sum(any(abs(v)>R('1e-28') for v in W.values()) for W in G.values()))
