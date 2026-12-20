"""R(2 log(v)-L_v) on the overlapping I=(7,13,15) edge.
Same log coordinates as v20edgeH; each part has a linearly reducible chart.
"""
from v20edgeH import *
from v20cycle_probe import paths0
def value():
    p=sy.pi;L=sy.log(2)
    return (-709*p**4/3240-sy.Rational(178319,8640)-10*p**2*sy.zeta(3)/9
            -5*p**2*L**2/3+5*L**4/3+515*p**2/2592+sy.Rational(1991,270)*sy.zeta(3)
            +40*sy.polylog(4,sy.S.Half)+30*sy.zeta(5))
def formG(mode):
    t,f,g,l,j=ring().gens()[:5]
    A=1+f;B=1+g;C=1+l;J=1+j;U=C*J-1
    logs={
        'vtop':[(U+j*C*t,2)],
        'vbottom':[(U+J*C*t,-1)],
        'B':[(B,-3)],
        'rest':[(t,-1),(C,-5),(J,-1),(A,-1),(C+g,3),(C+f,1)],
        'unit':[]}
    pref=[(g,2),(t,2),(A,-1),(J,-1),(U,-2),(C+g,-1),(C+f+g,-4),(1+t,-4),(A+f*t,-3)]
    num=[([(A,1),(1+t,1),(U,1)],1),([(l,1),(t,1)],-1)]
    n=1 if mode=='unit'else 2
    N=4+n
    W=zero(n)
    if n>1:W[1,0]=1
    D={}
    for H,m in logs[mode]:add(D,H,W,m)
    for q,h in [*pref,*sum((S for S,m in num),[])]:add(D,q,zero(n))
    for y in (t,f,g,l,j):add(D,y,zero(n))
    K=Set(D)
    out={}
    for q,d in num:
        c,h=K.product([*pref,*q])
        if h not in out:out[h]=zero(N+1,n)
        out[h][0,n-1]+=d*c
    return D,out,N,logs[mode]
def candidate(mode):
    D,E,N,logs=formG(mode)
    V=paths0([pp(h)for h in D],m=range(5))
    return [a for a in V if not a[0]and (not a[1]or a[3][-1]==2)]
def G(mode,order=None,show=False):
    D,A,N,logs=formG(mode)
    if order is None:order=candidate(mode)[0][-2]
    assert all(lead(H,order)[1]==1 for H,m in logs)
    Z=mzv(N)
    C=Z.base if mode=='unit'else join(Z.base,zero(1,Z.r))
    st=time.monotonic()
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(h[k]>=0 for h in A)
        if show:print(mode,i,j,L.n,L.s,len(A),drop,round(time.monotonic()-st,2),flush=True)
        if i==4 and any(c!=1 for u in L.flags for k,c in u):
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            A=forward(A,L,show)
            T=sum(A.values(),zero(N+1,L.dim))
            V=close(L,C,Z,T,show=show)
            break
        D,C=L.advance(C,Z,drop)
        A=forward(A,L,show)
        if i==3:
            for q,ops in basis(D):
                if A:A=descend(A,q,ops,50000)
        if i<4:D,C,A=rowbasis(D,C,A,False)
    else:
        h=sum(A.values(),zero(N+1,C.nrows()))
        V=coefficients(h,C,Z,N)
    assert not any(sy.expand(q)for q in V[:N])
    return sy.expand(V[N])
modes=('unit','rest','B','vbottom','vtop')
def run(show=False):
    p=results/'v20edgeG.json'
    V=json.loads(p.read_text())if p.exists()else {}
    T=V.get('pieces',{})
    for mode in modes:
        if mode in T:continue
        V=candidate(mode)
        order=V[0][-2];v=G(mode,order,show)
        T[mode]=dict(order=order,value=str(v),decimal=str(sy.N(v,65)))
        p.write_text(json.dumps(dict(pieces=T),indent=1)+'\n',encoding='utf8')
        print(mode,v,sy.N(v,30),flush=True)
        gc.collect()
    g=sy.expand(sum(sy.sympify(T[m]['value']) for m in modes if m!='unit'))
    assert not sy.expand(g-value())
    o=dict(scope='Integral of W0*(1+c v)*R*(2 log(v)-L_v)/v before common prefactor. The unit test has no logarithm and is excluded.',
           pieces=T,value=str(g),decimal=str(sy.N(g,84)))
    p.write_text(json.dumps(o,indent=1)+'\n',encoding='utf8')
    return g
if __name__=='__main__':
    print(run(True),flush=True)
