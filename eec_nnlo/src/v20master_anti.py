"""Exact 1+4 RR when each detector is linked to the opposite spectator."""
from v20master_rr import read,root,colors,C,R,Q,Ring,ctx
from v20cl import mult, B
from v20rv_fuchs import Sys,Mat,half
from collections import defaultdict,Counter
from math import factorial,comb
from functools import lru_cache

@lru_cache(None)
def source(i,r,s):
    ring=Ring.get(tuple('azdywWJqL'))
    a,z,d,y,w,W,J,q,L=ring.gens()
    A=1+w*a+W*d
    D=1+w*y+W*z
    K=d*W*(L+W*z+w*(1-L)*J*z)+y*w*(L+w*a+W*(1-L)*J*a)+d*y*w*W*(1-(1-L)*J)
    if i<2:
        vec=[(1,0,1,1,0,q*(D if i==0 else A))]
    else:
        u,v,sgn=(w,W,1) if i==2 else (W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J),
             (1,1,1,0,0,-u*(A-q+sgn*v*q*(a-d)*J)*(D-q+sgn*v*q*(y-z)*J))]
    out=[]
    for t,al,s0,inv,hp,poly in vec:
        for n in range(max(0,r+s-2),r+s+1):
            for m,v in (poly*K**n).terms():
                pa,pz,pd,py,b,g,j,u,c=map(int,m)
                if pd!=r or py!=s:continue
                f=v*((-1)**(n+r+s)*factorial(r)*factorial(s))/factorial(n)
                out.append((t+n,al,s0,inv,hp,pa,pz,b,g,j,u,c,f))
    return out

def inputs():
    return [(k,e,T) for k,e,T in read() if k in (68,189)]

@lru_cache(None)
def rows(e,m):
    m=tuple(map(int,m))
    f=e.count(3)-m[0]
    i=e.count(5)-m[1]
    j=e.count(10)-m[5]
    l=e.count(12)-m[7]
    r=m[2]
    s=m[4]
    assert f+i+j+l-r-s==1
    k,=[k for k,a in enumerate((3,6,8,9)) if m[a]]
    out=defaultdict(Q)
    for t,al,s0,inv,hp,a,z,b,g,G,u,c,v in source(k,r,s):
        A=i+a
        V=j+z
        coef=mult(i,a)*mult(j,z)*v
        if not coef:continue
        P=t-f
        w1=b-i-a
        w2=g-j-z
        # Eikonal integral. P means eta+P throughout.
        wt=(P,A,V,G,l,w1,w2,hp)
        power=-f
        # Reduce terminating 3F2 to rational powers of x and 1-x.
        if min(A,V,l)<=0:
            for n in range(1-min(A,V,l)):
                F=coef*mult(A,n)*mult(V,n)*mult(l,n)/factorial(n)*(-1)**n
                if F:out[wt,n,(power+n,c-P-n,u,al,s0,inv,())]+=F
        else:
            assert l==1
            out[wt,0,(power,c-P,u,al,s0,inv,(min(A,V),max(A,V),P,G))]+=coef
    return [(k,v) for k,v in out.items() if v]

def compile_table(data):
    table=defaultdict(lambda:defaultdict(Q))
    for idx,e,T in data:
        for c,n,m,a,d in T:
            for key,q in rows(e,m):
                table[key][idx,colors[c],n]+=q*Q(a,d)
    return {key:{p:v for p,v in values.items() if v} for key,values in table.items()
            if any(values.values())}

def grouped(table,h):
    eta=2*h+1
    @lru_cache(None)
    def scalar(wt,n):
        P,A,V,G,l,w1,w2,hp=wt
        QP=eta+P
        return (mult(eta,P)*mult(h+G,-l)*mult(QP,-A)*mult(QP,-V)
                *mult(h,w1)*mult(h,w2)/mult(2*h,w1+w2)*h**hp
                /mult(QP,n)/mult(h+G,n))
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (wt,n,(l,t,u,al,s0,inv,basis)),D in table.items():
        v=scalar(wt,n)
        assert l>=-1
        for j in range(2+l):
            w=v*comb(1+l,j)*(-1)**j
            for (idx,c,k),q in D.items():
                out[t+j,u,al,s0,inv,basis][idx,c]+=w*q*(h-1)**k
    return out

def reduce_bases(h,G):
    # Shift every non-terminating 3F2 to a common pair of lower parameters.
    P=2*h+4
    Qh=h+5
    K=(P-1)*(Qh-1)
    @lru_cache(None)
    def reduce_one(Y):
        if not Y:return {(0,2):C(1)}
        a,b,p,g=Y
        state={(0,0):C(1)}
        shifts=(list(range(1,a))+list(range(1,b))+
                [2*h+1+j for j in range(p,3)]+[h+j for j in range(g,5)])
        for r in shifts:
            new=defaultdict(lambda:C(0))
            for (j,k),v in state.items():
                u=v/r
                new[j,k]+=v-j*u
                new[j+1,k]+=j*u
                if k==0:new[j,1]+=u
                if k==1:
                    new[j,0]-=u
                    new[j+1,0]+=(1-K)*u
                    new[j,1]-=2*u
                    new[j+1,1]+=(4-P-Qh)*u
                    new[j+1,2]+=K*u
            state=new
        return state
    result=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (t,u,al,s0,inv,Y),W in G.items():
        for (j,g),v in reduce_one(Y).items():
            for i,w in W.items():
                result[t+j,u,al,s0,inv][i,g]+=v*w
    return result

def transfer(h,tab,N,angles=('.5',),shift=None):
    eta=2*h+1
    L=4*h-2
    pref=((-3*R.const_euler()*(h-1)).exp()*B(h,h)*eta.gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    P=eta+3
    q=h+5
    K=(P-1)*(q-1)
    f=(-half).hypgeom([1,1,1],[P,q])
    df=-half*(-half).hypgeom([2,2,2],[P+1,q+1])/(P*q)
    base=Sys(Mat([[0,1,0],[-K,2-P-q,K],[0,0,0]]),
             Mat([[0,-1,0],[1,2,0],[0,0,0]]),Mat([[f],[df],[1]]))
    base.v=base.step(C(1)/3,C(1)/6,base.v,2*N)
    G=reduce_bases(h,grouped(tab,h))
    return outer(base,G,-1,h,N,angles,shift)

def outer(base,G,offset,h,N,angles,shift=None):
    """Common three Euler transforms on columns x^offset (1-x)^(j-eta)."""
    eta=2*h+1
    L=4*h-2
    pref=((-3*R.const_euler()*(h-1)).exp()*B(h,h)*eta.gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    delta=half**(4*N//5) if shift is None else C(shift)
    @lru_cache(None)
    def F(j,u):
        return base.wt(0,j-eta).euler(5*h-1+offset+u,2,N)
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (j,u,al,s,inv),row in G.items():
        H=h+s
        T=F(j,u).flip().wt(inv,eta-L-H+offset+al)
        U=T.euler(L,H,N).flip()
        Z=U.euler(L+delta,4*h-1,N)
        def add(name,Q,w):
            for (key,g),v in row.items():
                out[key][name]+=pref*v*Q[g,0]*w
        fixed=[z for z in angles if z not in ('M0','M1','C_parameter')]
        for z,V in Z.values(fixed,N,True).items():
            a=C(z)
            add(z,V,a**(2*h-3)*(a*(1-a))**(h-1))
        for name,alpha,beta in (('M0',3*h-3,h),('M1',3*h-2,h),('C_parameter',3*h-2,h+1)):
            if name in angles:
                if name=='M1':
                    # alpha+beta=L, so the final Euler transform and the
                    # z integral combine into one ordinary beta functional.
                    X=(U.left(alpha+delta,beta+4*h-1+delta,N)+
                       U.flip().left(beta+4*h-1+delta,alpha+delta,N))*B(beta,4*h-1)
                else:
                    X=Z.left(alpha+delta,beta+delta,N)+Z.flip().left(beta+delta,alpha+delta,N)
                add(name,X,6 if name=='C_parameter' else 1)
    return out

if __name__=='__main__':
    import time
    start=time.monotonic()
    ctx.prec=164
    table=compile_table(inputs())
    G=grouped(table,C('1.023'))
    print(len(table),len(G),time.monotonic()-start)
    print(Counter(k[-1] for k in G))
    print(Counter(k[1:5] for k in G))
