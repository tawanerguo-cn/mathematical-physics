"""Radial and polynomial-endpoint reduction for faces 0 and 2 of group 65."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfpent65 import *
from v20rfpent65_ratio import factor
from v20rayform import Set,plus,times,Mat
from v20r00_chart import facts,fkey,order,ring
from v20rvjet_rat import gamma,b,Series
from v20kq import expgen
from v20rfpent65_push import fixed
from math import comb
from functools import lru_cache
@lru_cache(None)
def radial(m,a,g):
    v,_=gamma(((m-a,1),(a-g-m,1)),((-g,2),))
    q=v*b
    assert q.val()>=0
    t=q.series(7)
    return Series([Q(str(t.get(i,0)))for i in range(8)],prec=8)
def charts(j,w):
    assert j in (0,2)
    f,t,p,a,d,e=ring().gens()[:6]
    A=1+f;B=1+t;C=1+p
    H=1+a
    if j==0:
        L=p*t;R=(A+p)*B+a*p
        Z=A*B+p*H
    else:
        L=p*t*(A+a);R=B*(A*C+a*(A+p))
        Z=A*B*H+p*(A+a)
    assert R-L==Z
    W=pin.Pack(pin.mask(NN,j),(),0,7)
    X=W.X
    cols=[X.lookup[fkey(q)]for q in (d,e,H+d+e,d*L+e*R)]
    mapping=[[(u,1)]for u in (f,t,p,a,A,B,C)]
    fF=[(R if w else L,1)]
    fZ=[(Z,-1)]
    jac=[]
    if j==0:
        J=A+p
        mapping=[[(A,1),(p,-1)],[(t,1)],[(J,1),(f,-1),(p,-1)],[(a,1)],
                 [(J,1),(p,-1)],[(B,1)],[(A,1),(C,1),(f,-1),(p,-1)]]
        fF=[(A*B+a if w else t,1),(J,1),(p,-1),(f,-1)]
        fZ=[(1+f*B+a,-1),(J,-1),(p,1),(f,1)]
        jac=[(A,1),(J,1),(f,-2),(p,-3)]
    U=[(X.lookup[fkey(u)],q)for u,q in zip((f,t,p,a,A,B,C),mapping)]
    assert len(U)+len(cols)==X.n
    D=Counter()
    for g,h in U:
        for v,l in h:
            for k,y in facts(v):D[k]+=int(W.D[X.keys[g]][0,0])*l*y
    for g,v in fF+[(H,-1)]+[(u,0)for u,x in fZ+jac]:
        for k,x in facts(g):D[k]+=v*x
    D={k:Mat([[n]])for k,n in D.items()}
    Y=Set(D)
    links=[(k,Y.product(h)[1])for k,h in U]
    qF=Y.product(fF)[1]
    qH=Y.product([(H,1)])[1]
    qZ=Y.product(fZ)[1]
    qJ=Y.product(jac)[1]
    @lru_cache(None)
    def coeff(m,n,h,u):
        # alpha2^m alpha3^n -> (1-s)^m s^n
        rad=radial(m+n+2,u,h)
        base=times(qH,m+n+2+h-u)
        out=[]
        for i in range((n if w else m)+1):
            k=(m if w else n)+i
            c=comb(n if w else m,i)*(-1)**(i if w else n+1)
            t=plus(base,plus(times(qF,1+k-u),times(qZ,k+1)))
            out.append((t,rad*factor(u,k)*c))
        return out
    def project(A):
        V={}
        for y,M in A.items():
            m,n,h,U=(y[i]for i in cols)
            assert m>=0 and n>=0
            z=qJ
            for k,l in links:
                if y[k]:z=plus(z,times(l,y[k]))
            q=Series(M.entries(),prec=8)
            for e0,v in coeff(m,n,h,-U):
                r=plus(z,e0)
                V[r]=V[r]+v*q if r in V else v*q
        return {k:Mat(8,1,[q[i]for i in range(8)])for k,q in V.items()if q.length()}
    K=frozenset(k for k in D if len(k)>1)
    trial=order(K,(0,1,2,3))or order(K,(0,1,2,3),False,True)
    return D,project,trial
def evaluate(c,n,j,plan=False,use=None):
    from v20rayaudit import audit
    os.environ['RMV_PROJECT']='1'
    U=restore(tile(c,n,j)) if use is None else use
    tag=''if use is None else 'shift_'
    V=defaultdict(int);profiles=[]
    for w in (0,1):
        D,project,trial=charts(j,w)
        status('beta',c,n,j,w,trial)
        if plan:continue
        assert trial
        path=root/f'{tag}beta_{c}_{n}_{j}_{w}.json'
        if not path.exists():
            A=project(U)
            axis=trial[0]
            rays=audit(D,A,list(axis),False)
            assert all(p or q>0 for v,p,q in rays)
            status('support',len(A),len(rays))
            t,p=fixed(D,A,axis,str(path.with_suffix('')))
            save(path,[t,p])
            del A;gc.collect()
        t,p=read(path)
        profiles.append(p)
        for h,y in t.items():V[int(h)]+=s.sympify(y)
        cacheclear();gc.collect()
    if plan:return
    # Undo the rational normalization of the radial beta function.
    G=expgen(lambda n:(-1)**n*(2-2**n),7)
    ans={}
    for b0 in range(-7,1):
        y=s.expand(sum(V[j]*G[b0-j]for j in range(-7,b0+1)))
        if y:ans[str(b0)]=str(y)
    if use is not None:return ans,dict(beta=profiles)
    key=checkpt(c,n,j)
    if key.exists():
        ref,_=read(key)
        assert not any(s.expand(s.sympify(ans.get(i,'0'))-s.sympify(ref.get(i,'0')))for i in set(ans)|set(ref)),(ans,ref)
        status('beta verified',c,n,j)
    else:save(key,[ans,dict(beta=profiles)])
    return ans
if __name__=='__main__':
    for case in sys.argv[1:]:
        if case=='plan':continue
        c,n,*js=map(int,case.split(','))
        for j in (js or [0,2]):evaluate(c,n,j,'plan'in sys.argv)

