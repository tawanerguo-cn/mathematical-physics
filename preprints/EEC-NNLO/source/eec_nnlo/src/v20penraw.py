"""Uncontracted pentagons. Positive alpha pairs are two splits of the three energies."""
from v20pentail import *
from v20jetsch import gamma
from v20rvjet_scalar import rows,lower
from math import factorial,comb
from v20star import rise
from collections import Counter
from itertools import product
pairs=[(0,1),(0,2),(1,2)]
chain=(0,1,3,7,15)
@lru_cache(None)
def atoms():
    return {(c,e):P for c,e,n,P in rows() if n==chain}

@lru_cache(None)
def grouped(c,e):
    Q0=defaultdict(Rat);z=Rat([4,2])
    if c.startswith('t13_'):return tail13(c[4:],e)
    if c.startswith('cut_'):
        from v20jpent_full import split
        P=[[[m[0],m[1],m[3],m[2],m[4],m[5]]+[0]*5+[m[-1]],str(w)]
            for m,w in split(c[4:],e)[0].terms()]
    else:P=atoms()[c,e]
    for key,j,u in lower(e,chain,P):
        Q0[key]+=u*(z**j if j else Rat([1]))
    return {k:a for k,a in Q0.items()if a}

def orient(det,m):
    i,j=pairs[det]
    f=3-i-j
    ordij=lambda i:pairs.index(tuple(sorted([i,f])))
    if m[ordij(j)]<0 and m[ordij(i)]>=0:i,j=j,i
    a=ordij(i);b=ordij(j)
    return i,j,f,a,b

def masks(c,e,det,use=True):
    d=defaultdict(list)
    for key,q in grouped(c,e).items():
        m,k,*_=key
        i,j,f,a,b=orient(det,m)
        neg=tuple(u for u in (a,b)if m[u]<0)
        d[neg].append((key,q))
    return d

def make(c,e,det,neg):
    ctx.cap=15
    entries=masks(c,e,det)[neg]
    X,Y,R,U,V,l,t,u,s=ring().gens()[:9]
    x=X+U;y=Y;r=R+V
    S=x+y+r;T=X+Y+R;L=T+(1+l)*V
    e0=[x,y,r];e1=[X,Y,R]
    i,j,f,a,b=orient(det,entries[0][0][0])
    A,B,C=(e1[z]for z in (i,j,f))
    ta=1+t if neg else X**0
    tb=1+u if len(neg)>1 else X**0
    has=entries[0][0][1]
    assert has in (0,1)
    def mass(ii,jj):return e0[ii]*e0[jj]*s if has else X-X
    P=A*B+mass(i,j)
    D=A*C*ta+mass(i,f)
    F=B*C*tb+mass(j,f)
    J=D+F;H=P*J+D*F
    conn={}
    for Z,n in [(l,1),(1+l,-2),(x,2),(r,2),(Y,2),(S,-8),(J,-3),(H,2)]:add(conn,Z,Mat([[n]]))
    for Z in [X,Y,R,U,V,P,D,F,L]:add(conn,Z,zero(1))
    for Z in [t,u][:len(neg)]+([s]if has else []):add(conn,Z,zero(1))
    for Z,w in zip(e0,entries[0][0][3]):
        if w:add(conn,S-Z,zero(1))
    G=Set(conn);M=defaultdict(Rat);b0=Rat([0,1]);h=1+b0
    for (m,k,W,ends,d,nu,tau),coef in entries:
        assert k==has and orient(det,m)==(i,j,f,a,b)
        g,p=max(0,-m[a]),max(0,-m[b])
        n=d+g+p+k
        eta=tau[0]
        l0,l1,l2,l3=nu
        left=[(l,1-d+l2+l3),(1+l,2*d-3-sum(nu)+eta),(L,-1-eta),
          (S,-5+2+eta+sum(ends)-sum(W)),(Y,1),(U,l1),(V,l2),(X,l0),(R,l3),(x,-l0-l1),(r,-l2-l3),
          (J,n-2),(H,1-n),(e0[i],1),(e0[j],1)]
        left.extend((q,a0) for q,a0 in zip(e0,W)if a0)
        left.extend((S-z,-a0) for z,a0 in zip(e0,ends)if a0)
        for (ii,jj),k0 in zip(pairs,m):
            if k0:left.extend([(e0[ii],k0),(e0[jj],k0)])
        if g:
            left.extend([(t,g-1),(A,g),(C,g)])
            coef/=factorial(g-1)
        if p:
            left.extend([(u,p-1),(B,p),(C,p)])
            coef/=factorial(p-1)
        def pol(m):
            if m<=0:
                yield 0,0,0,1
            for j0 in range(m+1 if m>0 else 0):
                for a0 in range(m-j0+1):
                    yield j0,a0,2*(m-j0)-a0,comb(m,j0)*comb(m-j0,a0)*2**a0
        for (u0,u1,u2,u3),(v0,v1,v2,v3) in product(pol(m[a]),pol(m[b])):
            if (u1+v1)%2:continue
            loss=(u1+v1)//2
            z0=u0+v0+loss
            q=coef*(u3*v3*(-1)**v1)*rise(h,z0)*rise(Rat([Q(1,2)]),loss)/rise(h,loss)
            q*=Rat(gamma(n+1-z0).coeffs())
            w,v=G.product(left+[(F,u2),(D,v2),(J,-u2-v2-2*z0),(H,z0)])
            M[v]+=q*w
    return conn,{a:z for a,z in M.items()if z}
def assess(c,e,det,neg,verbose=True):
    from v20lastpath import search0
    D,A=make(c,e,det,neg)
    active=tuple(sorted({j for k in D for j in range(12)if deg(k)[j]}))
    modes=search0(D,active)
    cand=[u for u in modes if not u[0]and not u[1]]
    rays=audit(D,A,list(j for j in active if j),False)
    bad=[r for r in rays if r[1]==0 and r[2]<=0]
    if verbose:print(e,det,neg,'data',len(A),'rays',len(rays),'bad',bad,'orders',len(cand),cand[:1],flush=True)
    return cand

def tail13(c,e):
    from v20jpent_master import primitive,together0
    y,r,p,f,d=sy.symbols("y r p f d")
    assert 13 in e
    D=together0(primitive(c,e,0)[1],1)
    U=sy.cancel((1-f-p)*(1-y)*D)
    n=1 if 9 in e else 0
    if n:U=sy.cancel(U*(1-y-r))
    assert sy.Poly(U,p,f).total_degree()<=1
    C=defaultdict(Rat)
    for k in range(3):
        A=sy.Poly(U.subs({p:int(k==0),f:int(k==2)}),y,r,d)
        m=tuple(int(j==k)-int(j==1)for j in range(3))
        for (i,j,l),v in A.terms():
            C[m,0,(-n,i,j),(0,1,0),2,(0,0,0,0),(0,)]+=Rat([0]*l+[Q(str(v))])
    return {k:v for k,v in C.items()if v}

def manual(det,neg):
    if det==0:return (5,4,2,1,0)
    pre=(5,3,4)
    if det==2 and not neg:return (5,3,0,1,4)
    return pre+((6,)if neg else ())+((1,2)if det==1 else (0,1))
def manual13(det,neg):
    return [(5,3,4,2,1),(5,3,1,2,4),(5,3,0,2,4)][det] if not neg else (5,3,6,4,2,1)
def compact(T,D,order):
    """Fix the energy gauge at one, then collect the remaining powers.
    All non-coordinate denominators stay factored at their lowest powers.
    """
    if len(T)<25:return T
    K=Set(D)
    axes=[K.lookup.get(fkey(ring().gens()[t])) for t in order]
    if None in axes:return T
    rest=[i for i in range(K.n)if i not in axes]
    lo=tuple(map(min,zip(*T)))
    P=[]
    for f in K.keys:
        y=defaultdict(int)
        for m,c in f:y[tuple(m[t]for t in order)]+=c
        terms=[(h,c)for h,c in y.items()if c]
        if not terms:return T
        P.append(terms)
    W=T
    while rest and W:
        i=min(rest,key=lambda j:(len(P[j]),max(k[j]for k in W)-lo[j]))
        rest.remove(i);terms=P[i]
        bins=defaultdict(dict)
        for k,v in W.items():bins[k[i]][k]=v
        for e in range(max(bins),lo[i],-1):
            block=bins.pop(e,{})
            for k,v in block.items():
                if not v:continue
                for vec,z in terms:
                    u=list(k);u[i]-=1
                    for j,vv in zip(axes,vec):u[j]+=vv
                    from v20jseven_forward import add as increment
                    increment(bins[e-1],tuple(u),v if z==1 else v*z)
        W={k:v for k,v in bins[lo[i]].items()if v}
        if len(W)>3*len(T):return T
    return W if len(W)<len(T)else T
def compute(c,es,det,neg,order=None,jmax=1,show=True):
    ctx.cap=16
    order=order or (manual13(det,neg) if 13 in es[0] else manual(det,neg))
    N=len(order)+jmax+1
    combined=defaultdict(Rat)
    for e in es:
        D0,T=make(c,e,det,neg)
        if combined:assert D0==D
        D=D0
        for k,z in T.items():combined[k]+=z
    E={k:t for k,t in combined.items()if t}
    rays=audit(D,E,list(order),False)
    bad=[r for r in rays if r[1]==0 and r[2]<=0]
    print(c,es,det,neg,'axes',order,'rays',len(rays),'bad',bad,flush=True)
    assert not bad
    K=mzv(N);C=K.base
    A=vectors(E,N);start=monotonic()
    for i,j in enumerate(order):
        if show:print('stage',j,C.nrows(),len(A),round(monotonic()-start,2),flush=True)
        if C.nrows()*len(A)>20000:
            A=compact(A,D,order[i:])
            if show:print('combined',len(A), flush=True)
        assert C.nrows()<=500 and C.nrows()*len(A)<1200000
        L=Stage(D,order[i:])
        q=Set(D).lookup.get(L.x0)
        drop=q is None or all(u[q]>=0 for u in A)
        if i+1==len(order):
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            h=terminal(A,L)
            vals=resolved(L,C,K,h,show=show)
            break
        assert all(t==1 for a in L.flags for i0,t in a),L.flags
        D,C=L.advance(C,K,drop)
        A=fast(A,L)
    F=pref0(N);G=[sy.expand(sum((-2)**j*F[i-j]for j in range(i+1)))for i in range(N+1)]
    out={str(j-len(order)-1):str(sy.expand(sum(vals[i]*G[j-i]for i in range(j+1))))for j in range(N+1)}
    if show:print('answer',out,flush=True)
    return dict(color=c,es=es,det=det,neg=neg,order=order,rank=C.nrows(),rays=len(rays),bad=bad,b=out)

es0=[(3,11),(3,9,11),(3,10,11)]
def jobs(label,c='FFF',es=es0,jmax=1,todo=(1,2,0),show=False):
    p=results/('v20penraw_'+label+'.json')
    data=json.loads(p.read_text(encoding='utf8'))if p.exists() else {}
    for det in todo:
        for neg in sorted(masks(c,es[0],det)):
            k=str(det)+'_'+''.join(map(str,neg))
            if k in data:continue
            q=compute(c,es,det,neg,jmax=jmax,show=show)
            data[k]=q
            print(label,k,[q['b'].get(str(i))for i in range(-5,-2)],flush=True)
            p.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    return data
if __name__=='__main__':
    import sys
    for label in sys.argv[1:]:
        es=es0 if label=='all'else [es0[int(label)]]
        jobs('F'+label,es=es,show=True)
