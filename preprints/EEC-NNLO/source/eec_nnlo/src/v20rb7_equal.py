"""Contraction onto an eight-dimensional Fuchs system for masks 5,6,7."""
from v20rb7_eqsys import *

def w_reduce(h,base,amin,smax):
    # Unnormalized beta average w^(h+a-1)(1-w)^(h+d-1) f(xi/w).
    M=base.B.tolist()
    A=(base.A+base.B).tolist()
    l=AP([0,1])
    theta=AP([0,-1,1])
    @lru_cache(None)
    def red(a,d,i):
        if a==amin and a+d==smax:return {i:AP([1])}
        z=1/(h+d)
        if a>amin:prev=red(a-1,d+1,i);q=h+a-1
        else:prev=red(a,d+1,i);q=2*h+a+d
        row=defaultdict(lambda:AP([]))
        for j,p in prev.items():
            row[j]+=p*q-p.derivative()*theta
            for k in range(len(A)):
                if M[j][k] or A[j][k]:row[k]+=p*AP([M[j][k],-A[j][k]])
        return {k:p*z for k,p in row.items()}
    return red

def equal_project(h,table,N,debug=False):
    tick=time.monotonic()
    def show(*args):
        if debug:print(*args,round(time.monotonic()-tick,2),flush=True)
    eta=2*h+1
    powb=[(h-1)**k for k in range(6)]
    @lru_cache(None)
    def factor(p,i,j,y,hp,l,t):
        return mult(eta,p-j-i)*mult(eta+p,-y)*mult(h+l,t-l)*h**hp/B(h,h)
    sigs={k[:5]for k,t,u in table}
    base,red=rational(h,sigs,N)
    show('inner',len(sigs))
    Y=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (k,(x,l,a,s,t),u),row in table.items():
        w=factor(*k[:4],*u)
        target=Y[k,x,l,a,s,t]
        for (idx,col,b),v in row.items():target[idx,col]+=v*powb[b]*w
    show('scalars',len(Y))
    P=defaultdict(lambda:AP([]))
    for (k,x,l,a,s,t),row in Y.items():
        cols=red(*k[:5])
        for key,w in row.items():
            for i,p in enumerate(cols):
                if p:P[k[5],k[6],x,l,a,s,t,key,i]+=p*w
    show('contract',len(P))
    amin=min(a-p.degree()for (a,d,*_),p in P.items())
    smax=max(a+d for a,d,*_ in P)
    offset=min(k[2]for k in P)
    low=min(k[3]-p.degree()for k,p in P.items())
    F=w_integral(h,base,amin,smax,N)
    leg=w_reduce(h,F,amin,smax)
    show('euler',amin,smax,offset,low)
    xx=AP([1,-1]);L=AP([0,1])
    @lru_cache(None)
    def poly(x,j):return xx**(x-offset)*L**(j-low)
    Z=defaultdict(lambda:AP([]))
    for (a,d,x,l,b,s,t,key,i),p in P.items():
        for k,v in enumerate(p.coeffs()):
            if not v:continue
            r=poly(x+k,l-k)*(v*(-1)**k)
            Z[a-k,d,b,s,key,i]+=r
            if t:Z[a-k,d,b+1,s,key,i]-=r
    show('poly',len(Z))
    G=defaultdict(lambda:AP([]))
    for (a,d,b,s,key,i),p in Z.items():
        for j,q in leg(a,d,i).items():G[b,s,key,j]+=p*q
    show('output',len(G))
    res=defaultdict(dict)
    for (a,s,key,i),p in G.items():
        for j,v in enumerate(p.coeffs()):
            res[j+low,0,a,s,0][key,i]=v.mid()
    return F,res,offset

def equal(h,tab,N,angles=('0.5',),shift='1e-16',reg='1e-17',debug=False):
    F,G,offset=equal_project(h,tab,N,debug)
    return outer_fast(F,G,offset,h,N,angles,shift,reg)

if __name__=='__main__':
    import sys
    from v20master_rr import collect,evaluate
    ctx.prec=665
    T=inputs(tuple(map(int,sys.argv[1:]))or(230,234))
    t=time.monotonic()
    tab=equal_table(T)
    print('compiled',len(tab),time.monotonic()-t,flush=True)
    h=C('1.043').mid()
    ans=equal(h,tab,180,('0.5','M1'),'1e-12','1e-13',True)
    print('transfer',time.monotonic()-t,flush=True)
    ref=evaluate(collect(T),h-1,148)
    for key,row in ans.items():print(key,row['0.5'].str(14),(row['M1']/ref[key][1]-1).str(9))


