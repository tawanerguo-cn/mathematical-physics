"""Two angular denominators and the exterior pole S14.

Use three positive ratios t=v/(1-v), s=r/(x+y), q=x/y.
All letters except the last crossing q-1 are positive polynomials.
"""
from collections import defaultdict
from functools import lru_cache
from math import prod
import json,time,sys
from flint import fmpq_mat as Mat,fmpq as Q
import sympy as sy
from v20rfthirteen import rank,emit,cases,results,valdict,ring,Set,plus
from v20rfthirteen_tri import records,angular,project_ang,W,beam,zero,clean
from v20stage import Stage,add,eye,MZV,deg
from v20jetpair_exact import mul,gamma_ratio
from v20jetdbl_general import close
from v20jetdbl_general_prepare import terminal
from v20rfsplit import strong
from v20rfthirteen_split import fragments

def initial(Z,ch,basis,pure=False):
    T=[sy.expand(v*2/3)for v in gamma_ratio((6,2),(8,))]
    T[0]-=sy.S.Half
    U=[2*v for v in gamma_ratio((1,1,-1,-1),(2,-2))]
    identity=gamma_ratio((),())
    core=[identity,T]
    if ch in (14,106,107):core.append([sy.S.Zero]*7)
    elif ch:core.append([a/2-3*t for a,t in zip(identity,T)])
    if pure:
        assert ch in (0,14,106,107)
        T[0]+=sy.S.Half
        core=core[1:]
    V=Mat(len(basis)*len(core),Z.r)
    for k,f in enumerate(core):
        for l,a in enumerate(basis):
            g=U if a==3 else identity
            for n,v in enumerate(mul(f,g)):
                for term in sy.Add.make_args(v):
                    if not term:continue
                    c,p=term.as_coeff_Mul();j=Z.basis.index(p)
                    assert n==Z.w[j]
                    V[k*len(basis)+l,j]+=Q(str(c))
    return V
def geometry(ch,J,basis,transfer=False,pure=False):
    t,s,q=ring().gens()[:3]
    T,S,Q0=1+t,1+s,1+q
    v=[(t,1),(T,-1)]
    e=[(T,-1)]
    y=[(S,-1),(Q0,-1)]
    x=y+[(q,1)]
    r=[(s,1),(S,-1)]
    f=y+[(S*Q0-q,1)]
    g=y+[(S*Q0-1,1)]
    u=[(S,-1)]
    jacobian=[(T,-2),(S,-3),(Q0,-2)]
    w=e+y+[(T*S*Q0-t,1)]
    a6=e+y+[(S*Q0+t*q,1)]
    a3=e+u+[(T*S-t,1)]
    if ch==106:
        # r/x=s, (x+r)/y=q.
        assert basis==(0,1)
        y=[(Q0,-1)];g=y+[(q,1)]
        r=x+[(s,1)]
        u=[(S,-1),(Q0,-1),(1+s+q,1)]
        f=[]
        w=e+y+[(T*Q0-t,1)]
        jacobian=[(T,-2),(S,-2),(Q0,-3),(q,1)]
    if ch==107:
        # (y+r)/x=s, r/y=q.
        y=y+[(s,1)]
        r=y+[(q,1)]
        x=[(S,-1)]
        f=x+[(s,1)]
        g=[(S,-1),(Q0,-1),(S*Q0-s,1)]
        u=[(S,-1),(Q0,-1),(S*Q0-s*q,1)]
        w=e+[(S,-1),(Q0,-1),(T*S*Q0-t*s,1)]
        jacobian+=[(s,1)]
    z=v+y
    # A, 1-A, Q_0-A
    a,o,d={3:(a3,v+u,v+x),6:(a6,v+f,v+r),7:(e,v,v+g),
           14:(v+x,e+y+[(T*S*Q0-t*q,1)],e+u+[(T*S-t,1)]),
           106:(v+g,e+y+[(T*Q0-t*q,1)],e),
           107:(v+r,e+[(S,-1),(Q0,-1),(T*S*Q0-t*s*q,1)],e+x+[(T*S-t*s,1)]),
           0:([],[],[])}[ch]
    if pure:
        assert not transfer and not J and ch in (0,14,106,107)
        w=[]
        d=o
    m=2+int(bool(ch))-int(pure)
    h=len(basis)
    D={}
    def bind(L,C):
        for p,n in L:add(D,p,C,n)
    def fm(C):return Mat([[int(z)for z in row]for row in C.tolist()])
    R,B=beam.conn();M=[None]*6
    M[2],M[0],M[5],M[3]=R
    M[1]=B[0][:4,:4]-R[3]
    M[4]=B[1][:4,:4]-R[1]
    for L,G in zip((x,y,r,f,g,u),M):
        assert all(not G[l,j] for l in basis for j in range(4)if j not in basis)
        bind(L,fm(sy.kronecker_product(sy.eye(m),G.extract(basis,basis))))
    def twist(L,rows):
        C=sy.Matrix(rows)[:m,:m]
        bind(L,fm(sy.kronecker_product(C,sy.eye(h))))
    if transfer:
        # Split the leg-one precision between its original value and
        # a leaf transferred from leg 2. A stays fixed, z becomes z U.
        a0=ring().gens()[3]
        U=[(a0,1),(1+a0,-1)]
        V=[(1+a0,-1)]
        def mix(left,right):
            def pol(F,k):
                return prod((p**(n*k)for p,n in F if n*k>0),start=ring().constant(1))
            num=pol(left,1)*pol(right,-1)+a0*pol(right,1)*pol(left,-1)
            return [(num,1),(1+a0,-1)]+[(p,n)for p,n in left+right if n<0]
        if transfer=='23':
            # The measured energies do not split. The fraction U now
            # multiplies r. The moving S6 or S7 pole is affine in U.
            if ch==6:
                a=mix(w,a)
                o=mix(z,o)
                d=d+U
            else:
                assert ch==7
                a=mix(a3,a)
                o=mix(v+u,o)
                d=mix(v+x,d)
        else:
            w=mix([],w)
            if ch:d=mix(o,d)
            z=z+U
        bind(U,2*eye(h*m))
        jacobian+=[(1+a0,-2)]
    bind(v,6*eye(h*m));bind(e,eye(h*m))
    if pure:
        twist(z,[[-2,0],[0,-2]])
        twist(a,[[0,0],[0,-8]])
        twist(o,[[0,0],[6,2]])
    else:
        twist(z,[[0,0,0],[-1,-2,0],[0,0,-2]])
        twist(w,[[0,0,0],[1,-6,0],[1,-6,0]])
    if ch and not pure:
        twist(a,[[0,0,0],[0,0,0],[0,0,-8]])
        twist(d,[[0,0,0],[0,0,0],[-1,6,2]])
        twist(o,[[0,0,0],[0,0,0],[4,0,0]])
    fixed=a6 if 5 in J else a3 if 12 in J else []
    if fixed:bind(fixed,Mat(h*m,h*m))
    K=Set(D)
    # d v d r d y = dt ds dq / [(1+t)^2(1+s)^3(1+q)^2].
    expr=[x,y,r,f,g,u,v,e,z,w,a if ch else [],o,d,fixed]
    if transfer:expr+=[U,V]
    jac=K.product(jacobian)
    axes=[K.product(F)for F in expr]
    assert jac[0]==1 and all(t==1 for t,_ in axes)
    return D,jac[1],[h for _,h in axes]

@lru_cache(None)
def setup(ch,J,basis,transfer=False,pure=False):
    D,jac,axes=geometry(ch,J,basis,transfer,pure)
    Z=MZV(6);C=initial(Z,ch,basis,pure)
    order=(3,0,1,2)if transfer else (0,1,2)
    layers=[]
    for j,i in enumerate(order):
        L=Stage(D,order[j:])
        print('system',ch,J,i,L.n,L.s,L.r0,L.r1,L.flags,flush=True)
        layers.append(L)
        if i==2:
            L.E=eye(L.dim);L.out=Mat(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[i]}
        elif transfer=='23':
            D,C=L.advance(C,Z)
        elif i==3:
            D,C=L.advance(C,Z,True)
        else:
            if L.r0:
                # Spurious zero solution when the v roots coalesce at r=0.
                # The actual regularized boundary must not contain this mode.
                assert not L.P0*C,(i,L.r0)
            assert not L.r1,(i,L.r1)
            D,C=L.advance(C,Z)
    return jac,axes,layers,C,Z

def single(key,data):
    from v20rfbeam_core import angular as kernel
    from v20rfour import degree
    I,p,J=key
    assert len(p)==1 and p[0]in range(4)
    assert set(J)<=({6,7,14}if p[0]in (0,2)else {3,5,6,7,12,13,14})
    def raw():
        for c,G in data.items():
            for j,X,D,w,idx in G:
                if p[0]in (0,2):
                    X=(*X[:2],X[3],X[2]);D=(D[1],D[0],D[3],D[2],D[4])
                assert min(D[1],D[3])<=-1 and max(D[1],D[3])>=0
                yield (c,D[1],D[3]),len(I),J,5-degree(I,J,X),j,X,(D[0],D[2],D[4]),w
    V=defaultdict(zero)
    for (((c,i,l),*tag),*ex,d,e,k),w in angular(raw()).items():
        for (r,U),a in kernel(d+1+i,e+1+l,k):
            V[(c,*tag),r,plus(ex,U)]+=a*w
    return clean(V)
def rational(key,data,ch,jac,axes,basis,tab=None,pure=False):
    if tab is None:tab=single(key,data)if len(key[1])==1 else project_ang(angular(records(key,data)))
    n=key[-1].count(ch%100)if ch else 0
    out=defaultdict(zero)
    @lru_cache(None)
    def monomial(ex):
        return tuple(p+sum(t*z for t,z in zip(ex,vals))for p,vals in zip(jac,zip(*axes)))
    for ((idx,m,a,e,i,j,H),l,ex),coef in tab.items():
        if ch==106:assert ex[3]==0
        j-=key[-1].count(12)
        for (q,k,ap,z,p,chi),w in W(H,m,n).items():
            if pure:
                assert z>=0 and not i
                if z or not q:continue
                q-=1
            h=monomial((*ex,a,e,z-1-m,k+i,ap,p,chi,j))
            out[h,len(basis)*q+basis.index(l)]+=coef*w
    V={}
    for (h,i),w in clean(out).items():
        if h not in V:V[h]=Mat(7,len(basis)*(2+int(bool(ch))-int(pure)))
        assert w.prec>=7
        for k in range(7):V[h][k,i]=w[k]
    return {h:w for h,w in V.items()if w}
def evaluate(key,data,show=True,tab=None,pure=False):
    ch=next((i for i in key[-1]if i in (3,6,7,14)),0)
    assert not ch or set(key[-1])<={ch,13}
    if key[1]==(1,) and ch in (6,7):ch+=100
    basis=(0,1+key[1][0]//2)if len(key[1])==1 else tuple(range(4))
    jac,axes,layers,C,Z=setup(ch,tuple(k for k in (5,12)if k in key[-1]),basis,pure=pure)
    V=rational(key,data,ch,jac,axes,basis,tab,pure)
    for L in layers:
        if not V:return {}
        if show:print('integrate',L.j,L.n,len(V),flush=True)
        if L.j<2:V=strong(V,L,7,1,False,3)
        else:
            h=terminal(V,L)
            if not h:return {}
            value=close(L,C,Z,h,show=show)
            return valdict({i-6:8*z for i,z in enumerate(mul(value,gamma_ratio((-2,),(1,))))})

def run(ids):
    path=results/'v20rfthirteen_rows.json'
    table=json.loads(path.read_text('utf8'))
    conjugate=None
    if 135 in ids and '228' in table:
        conjugate=next(t for i,t in enumerate(cases())if i==228)
    pending={i:t for i,t in enumerate(cases())if i in ids}
    def resolve(i):
        key,data=pending[i]
        print('start',i,key,flush=True)
        bank=results/f'v20rfthirteen_parts_{i}.json'
        parts=json.loads(bank.read_text('utf8'))if bank.exists()else {}
        dep=rank(data)
        V={c:defaultdict(int)for c in data if c not in dep}
        for sub,T in (fragments(key,data)if len(set(key[-1]))>1 else [(key,data)]):
            from v20rfthirteen_fan import audit_group
            check=audit_group(sub,T)
            assert 'resonance'not in check,check
            for c in sorted(V,key=lambda x:len(T[x])):
                ticket=str((sub[-1],c))
                if ticket not in parts:
                    if i==135 and sub[-1]==(14,14) and conjugate is not None:
                        from collections import Counter
                        A=Counter(records(sub,{c:T[c]}))
                        K,U=conjugate
                        B=Counter((*r,-w)for *r,w in records(K,{c:U[c]}))
                        assert A==B
                        parts[ticket]={j:str(-sy.sympify(z))for j,z in table['228']['b'][str(c)].items()}
                    else:parts[ticket]=evaluate(sub,{c:T[c]})
                    emit(bank,parts)
                for j,t in parts[ticket].items():V[c][int(j)]+=sy.sympify(t)
                print('done',i,ticket,flush=True)
        for c,weights in dep.items():
            V[c]={j:sum(sy.Rational(str(w))*V[q][j]for q,w in weights.items())for j in range(-6,1)}
        b={str(c):valdict({j:sy.expand(z)for j,z in v.items()})for c,v in V.items()}
        if str(i)in table:
            reference=table[str(i)]['b']
            assert b.keys()==reference.keys()
            for c,V in b.items():
                for j in V.keys()|reference[c].keys():
                    diff=sy.expand(sy.sympify(V.get(j,'0'))-sy.sympify(reference[c].get(j,'0')))
                    assert not diff,(i,c,j,diff)
            print('independent equality',i,flush=True)
        else:
            table[str(i)]=dict(I=key[0],p=key[1],J=key[2],count={c:len(Y)for c,Y in data.items()},
                id=next(iter(data.values()))[0][-1],b=b,method='positive triangle',table=bank.name)
            emit(path,table)
    failed=[]
    for i in ids:
        try:resolve(i)
        except Exception as exc:
            import traceback
            traceback.print_exc()
            print('defer',i,repr(exc),flush=True)
            failed.append(i)
    if failed:raise RuntimeError(('unresolved groups',failed))
if __name__=='__main__':run(list(map(int,sys.argv[1:]))or [127,135,219,228])
