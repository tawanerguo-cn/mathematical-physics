"""Unpinched 013715 maximal-cut tails by five separate energy fractions.
No integration by parts in the external Gram variable; no split into H kernels.
"""
from v20last import *
from v20jetdbl_general_prepare import terminal,roots
from v20jetdbl_general import close as resolved
from v20jseven_forward import fast
from v20rayaudit import audit
from v20kq import expgen
from time import monotonic
@lru_cache(None)
def coeffs(color,det):
    from v20jpent_master import full0,together0
    x,y,r,p,q,f,v,d=sy.symbols('x y r p q f v d')
    raw=together0(full0(1 if det==1 else 2,color),2 if det==1 else 1).subs(v,y+r)
    F=sy.cancel((1-p-f)*raw)
    terms=[]
    for a in [p,q,f]:
        v=sy.cancel(F.subs({p:int(a==p),f:int(a==f)}))
        n,D=sy.fraction(v)
        vals=sy.factor_list(D)
        mapping={y:'Y',1-y:'xz',1-r:'xy',1-y-r:'x'}
        den=[]
        for h,t in vals[1]:
            assert t==1,(h,t)
            K=next((k for k in mapping if sy.expand(h-k)==0 or sy.expand(h+k)==0),None)
            assert K is not None,h
            den.append(mapping[K])
            if sy.expand(h+K)==0:n=-n
        Z=n/vals[0]
        terms.append((den,sy.Poly(Z,y,r,d)))
    assert sy.cancel(F-sum(F.subs({p:int(a==p),f:int(a==f)})*v
                            for a,v in zip([p,q,f],[p,1-p-f,f])))==0
    return terms
def source(color,det,k):
    X,Y,R,U,V,l,t=ring().gens()[:7]
    x=X+U;y=Y;r=R+V
    S=x+y+r;T=X+Y+R;L=T+(1+l)*V
    den,poly=coeffs(color,det)[k]
    K={'Y':Y,'x':x,'xz':x+r,'xy':x+Y}
    conn={}
    def twist(q,n):
        add(conn,q,Mat([[n]]))
    b=Rat([0,1]);one=1+b*0
    for q,n in [(l,1),(1+l,-2),(x,2),(r,2),(Y,2),(S,-8)]:twist(q,n)
    for q in [X,R,U,V,L]:twist(q,0)
    for key in den:twist(K[key],0)
    base=[(l,-1),(1+l,1),(Y,1),(L,-1),(S,len(den)-3)]+[(K[z],-1)for z in den]
    base+=[[(x,1),(Y,1)],[(x,1),(r,1)],[(r,1),(Y,1)]][k]
    if det==1:
        # measure q. y is the only transverse vector. J=X+R.
        J=X+R
        for q,n in [(Y,-1),(J,-3),(X,2),(R,2),(T,2)]:twist(q,n)
        base+=[(Y,-1),(X,-1),(R,-1),(T,-1)]
        if k==1:
            terms=[([],b)]
        else:
            terms=[([(R if k==0 else X,2),(J,-2)],b),
                   ([(X,1),(R,1),(T,1),(Y,-1),(J,-2)],-(1+b)/2)]
    else:
        # measured p(2) or f(0). Integrate 1/D02 with one Schwinger parameter t.
        A,C=(X,R) if det==2 else (R,X)
        outer=r if det==2 else x
        J=Y+(1+t)*A
        H=T+t*(X+R)
        for q,n in [(C,-1),(J,-3),(Y,2),(A,2),(H,2),(t,0),(1+t,0)]:twist(q,n)
        base+=[(A,-1),(Y,-2),(J,1),(H,-2),(Y,1),(outer,-1)]
        if k==2-det:
            terms=[([],1-2*b)]
        else:
            shift=[(Y,2)] if k==1 else [(A,2),(1+t,2)]
            terms=[(shift+[(J,-2)],1-2*b),
                   ([(A,1),(Y,1),(H,1),(C,-1),(J,-2)],1+b)]
    table=defaultdict(Rat);F=Set(conn)
    for (j,h,n),v in poly.terms():
        q=Rat([0]*n+[Q(str(v))])
        for row,w in terms:
            c,z=F.product(base+[(Y,j),(r,h),(S,-j-h)]+row)
            table[z]+=c*(q*w)
    return conn,{k:v for k,v in table.items()if v}

def order0(det,k):
    if det==1:
        return (3,5,4,1,2) if k==1 else (3,5,1,2,4)
    return (3,5,4,6,2,1)
@lru_cache(None)
def pref0(n):
    g=expgen(lambda m:2**m-(-1)**m,n)
    P=sy.pi
    return [sy.expand(sum(g[i]*(-1)**(j-i-u)*(-1)**(u//2)*P**u/sy.factorial(u)
                     for i in range(j+1) for u in range(0,j-i+1,2))/2) for j in range(n+1)]
def evaluate(color,det,k,order=None,N=7,show=True,maxrank=410):
    ctx.cap=max(15,N+4)
    D,E=source(color,det,k)
    order=order or order0(det,k)
    check=audit(D,E,list(order),False)
    bad=[t for t in check if not t[1]and t[2]<=0]
    if show:print(color,det,k,'rays',len(check),'bad',bad,'terms',len(E),flush=True)
    assert not bad
    Z=mzv(N);V=Z.base
    A=vectors(E,N);start=monotonic()
    for i,j in enumerate(order):
        if show:print('axis',j,'rank',V.nrows(),'terms',len(A),round(monotonic()-start,2),flush=True)
        assert V.nrows()<=maxrank
        L=Stage(D,order[i:])
        q=Set(D).lookup.get(L.x0)
        drop=q is None or all(u[q]>=0 for u in A)
        if i+1==len(order):
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            h=terminal(A,L)
            vals=resolved(L,V,Z,h,show=show)
            break
        D,V=L.advance(V,Z,drop)
        A=fast(A,L)
    F=pref0(N)
    out={str(j-6):str(sy.expand(sum(vals[i]*F[j-i]for i in range(j+1))))for j in range(N+1)}
    if show:print(out,flush=True)
    return dict(color=color,det=det,term=k,order=order,rank=V.nrows(),rays=len(check),bad=bad,b=out)
def write(color,det,k,N=7,**kw):
    t=evaluate(color,det,k,N=N,**kw)
    f=results/f'v20pentail_{color}_{det}{k}_{N}.json'
    f.write_text(json.dumps(t,indent=2)+'\n',encoding='utf8')
    return t
if __name__=='__main__':
    import sys
    for v in sys.argv[1:]:
        c,d,n=v.split('-')
        for k in d[1:]:write(c,int(d[0]),int(k),int(n))
