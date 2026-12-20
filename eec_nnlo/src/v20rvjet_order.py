"""Detector 01 with c left to the penultimate axis as an independent check."""
from v20rvjet_d2 import *
from v20jric_d import system,D,L
from v20jric_seed import axis,relative,topH
from v20jpent_seed import initial,split,local,passage,column,clean,plus,dpseudo
def order():
    I=s.eye(2)
    Z=[(X,4*I),(Y,4*I),*system()[2:5],(c,-2*I),(D,2*I),(U,-3*I),system()[-1]]
    A=Push(Z,'X',[(X+1,None)])
    B=Push(A.next,'Y')
    J=Push(B.next,'h',endpoint=0)
    # The first three integrations use c^(-1-2b) as a spectator and never
    # integrate that factor. At c restore (1-c)^(-1-2b) from H_sigma.
    Z=J.next.copy()
    Z[ident(c)]+=eye(J.d)*2
    Z[ident(c-1)]-=eye(J.d)*2
    E=Push(Z,'c',endpoint=0)
    return A,B,J,E
def weights_alt():
    for (i,k,w,e,u,m,y),v in rows(2).items():
        for b0 in (0,1):
            f=((X,i),(Y,k),(S,w-1),(a,e-b0),(U,u),(D,m),(L,y),(1+X,-1),(c,-1),(E,b0))
            yield tuple((q,n)for q,n in f if n),b0,v*2/b
def seed(G,n):
    H=[w.extract([0,2],[0])for w in initial(n)]
    for p in G[:2]: H=axis(p,H,'achYX')
    J=G[2]
    return topH(J,H,'ach')
def at_c(G,n):
    from v20jpent_seed import endpoint
    F=G[-1]
    poles=[c,a-c,a-c+1,a*a+a+c,c-1]
    assert F.poles==poles
    O,P0,E0,N,C=F.M
    T=[split(q)for q in seed(G,n)]
    W=[[column(F.n)for _ in T]for _ in poles]
    def add(i,G,scale=1):
        for z,t in zip(W[i],G):plus(z,t,scale)
    Z,J=local(O,{1:P0,-1:N},T)
    add(0,J[0]);add(1,J[1]);add(3,J[-1])
    R,V=passage({0:O+P0+N,1:C+E0},Z)
    for i in (0,1,3):add(i,V[0])
    for i in (2,4):add(i,V[1])
    B,_=passage({0:C,1:-C-E0},R,True)
    check,D=local(C,{-1:E0},B)
    assert check==R
    add(2,D[-1],-1);add(4,D[0],-1)
    L,left=endpoint(O,T);Q,right=endpoint(C,B)
    assert not any(right)
    add(0,L);add(4,Q,-1)
    return relative(F,W,[{c:-x for c,x in v.items()}for v in left])
def test_order(prec=2):
    import v20rvjet_euler as eu, v20rvjet_aweight as aw
    from v20jric_fast import fast
    import v20jric_fast as jf
    import v20jric_local as jl
    import v20jric_restore as jr
    import v20rvjet_taylor as tt
    from v20jpent_finala import Integrals
    eu.NQ=aw.NQ=jf.NQ=jl.NQ=jr.NQ=prec
    tt.bcap=jl.bcap=pool.gens()[-1]**prec
    G=order();Y0=at_c(G,min(prec-1,6))
    ph=results/('v20rvjet_d2_alt_h.json'if prec==2 else 'v20rvjet_d2c_alt_h.json')
    if ph.exists():
        by={str(z):i for i,z in enumerate(P)}
        T={(tuple(sorted((by[i],k)for i,k in p)),l):Series([Q(x)for x in v],prec=prec)for p,l,v in json.loads(ph.read_text(encoding='utf8'))}
        q=3
    else:
        T=pack(weights_alt(),1)
        q=0
    for xp in G[q:]:
        if xp.name=='c':
            shift=((ident(c),1),(ident(c-1),-1))
            T={(monadd(p,shift),k):-v for (p,k),v in T.items()}
        eu.compress=fast if xp.name in 'XY' else compress
        if xp.name=='h':T=jr.restore(T)
        obj=(Euler if xp.name=='X' else jl.Taylor if xp.name=='Y' else tt.Taylor)(xp)
        T=obj.run(T)
        print(xp.name,shape(T),flush=True)
        if xp.name=='h':
            ph.write_text(json.dumps([[[[str(P[i]),k]for i,k in p],l,list(map(str,v.coeffs()))]for (p,l),v in T.items()],separators=(',',':')),encoding='utf8')
        obj.decompose.cache_clear();obj.edge.cache_clear();obj.partial.cache_clear();obj.coeff.cache_clear()
    I=Integrals(G,Y0)
    if prec==8:
        assert shape(T)[1]>0
        Z=I.contract(T);Q0=reg(gamma_key())
        V={k:s.expand(sum(Q0[i]*Z[k-i]for i in range(min(k+7,7)))) for k in range(-6,2)}
        assert not V[-6]and not V[-5]
        (results/'v20rvjet_d2c_alt.json').write_text(json.dumps(V,indent=2,default=str)+'\n',encoding='utf8')
        print(V,flush=True)
        return V
    I.cap=7
    I.left+=({},)*6;I.right+=({},)*6
    I.W={k:w+({},)*6 for k,w in I.W.items()}
    res=I.contract(T)
    print(res[-6],res[-5],flush=True)
if __name__=='__main__':
    import sys
    test_order(8 if '--full'in sys.argv else 2)

