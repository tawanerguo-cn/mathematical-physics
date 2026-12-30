"""Final Y period and 128-dimensional connection for the 104 FAf entries."""
from v20jbeam3 import *
from v20jetind_boundary import mzv

def final_system():
    R,A=conn();M=bconn()
    F=[s.kronecker_product(s.eye(8),a)+s.kronecker_product(m,s.eye(16))for m,a in zip(M,A)]
    return F

def reduce_y(V,F,shift0=2):
    groups=defaultdict(lambda:defaultdict(zero))
    for (idx,k,t),v in V.items():
        for (m,n,E),w in apart(1,t).items():
            assert not any(E)
            groups[idx,m,n][k]+=w*v*(-1)**(t[1]%2)
    A=[smrow(f)for f in F]
    S=smrow(sum(F,s.zeros(F[0].rows)))
    while True:
        key=max(groups,key=lambda r:abs(r[2]+1))
        idx,i,n=key
        if n==-1:break
        init=clean(groups.pop(key))
        if not init:continue
        inv=defaultdict(zero);v=init
        for l in range(N+2):
            g=-b/(n+1)
            v={j:t*g for j,t in v.items()if any(t[k] for k in range(8))}
            if not v:break
            accumulate(inv,v)
            v=matmul(S if n>=0 else A[i],v)
        for j in range(3):
            if i==j:continue
            p=[0]*3;p[i]=n+1;p[j]-=1
            T=matmul(A[j],inv)
            for (m,a,E),w in apart(1,tuple(p)).items():
                if (m,a)==(i,n):
                    assert n>=0 and w==1
                    continue
                assert abs(a+1)<abs(n+1)
                accumulate(groups[idx,m,a],T,w)
    assert all(not any(v[i]for i in range(shift0)) for t in groups.values()for v in t.values())
    return {(idx,j,k):[v[i]for i in range(shift0,9)]for (idx,j,n),t in groups.items()for k,v in t.items() if any(v[i]for i in range(shift0,9))}

def make():
    V=mid()
    F=final_system()
    t=reduce_y(V,F)
    print('reduced',len(t),Counter(k[1] for k in t),flush=True)
    (results/'v20jbeam3_rows.json').write_text(json.dumps([[*k,list(map(str,v))]for k,v in sorted(t.items())],separators=(',',':'))+'\n',encoding='utf8')
    return t

def beamstart():
    P,R=tconn()
    # W(x)=(1-x)^(2b)U(x), near 1 it is (1-x)^(2b)e0.
    v=[s.Matrix([1,0,0,0])]+[s.zeros(4,1)]*N
    A=horizontal(R+2*s.eye(4),P,v,2)
    m=gamma_ratio((2,-2),())
    return [(-q).col_join(-q) for q in A],[s.Matrix([u/2]+[0]*7)for u in m]

def makeC(F):
    C=boundary(*conn())
    out=[]
    for V,rho in zip(beamstart(),[5,7]):
        H=[]
        for k in range(N+1):
            x=sum((s.kronecker_product(V[j],C[k-j])for j in range(k+1)),s.zeros(128,1)).applyfunc(s.expand)
            assert ((F[1]-rho*s.eye(128))*x).applyfunc(s.expand).is_zero_matrix
            H.append(x)
        out.append(H)
    return out

def loadrows():
    return {(idx,j,k):list(map(Q,w))for idx,j,k,w in json.loads((results/'v20jbeam3_rows.json').read_text(encoding='utf8'))}
@lru_cache(None)
def euler_basis():
    return periods(N)

def result(F,pairs,base=None,rates=(5,7),drazin=None):
    from v20jetmix_exact import sparse,apply,axpy,encode,decode,O
    C=makeC(F) if base is None else base
    A=[sparse(m)for m in F]
    L=F[0]
    if drazin is None:
        P=s.zeros(L.rows)
        if L.nullspace():
            U=s.Matrix.hstack(*L.nullspace())
            V=s.Matrix.hstack(*L.T.nullspace()).T
            P=U*(V*U).inv()*V
        D=sparse((L+P).inv()-P)
        proj=sparse(P)
    else:
        proj,D=map(sparse,drazin)
    G=euler_basis()
    @lru_cache(None)
    def g(w):return encode((-1)**(len(w)-1)*G(tuple((0,1,-1)[j]for j in w)))
    T=[[[O]*L.rows for k in range(N+1)]for i in range(3)]
    for n in range(N+1):
        v=[encode(s.expand(x+y))for x,y in zip(C[0][n],C[1][n])]
        axpy(T[1][n],[encode(s.expand(-x/rates[0]-y/rates[1]))for x,y in zip(C[0][n],C[1][n])])
        def rec(w,col):
            k=n+len(w)+1
            if k>N or not any(col):return
            for j in range(3):
                f=g(w+(j,))
                if f:axpy(T[j][k],col,f)
                if k<N:rec(w+(j,),apply(A[j],col))
        rec((),v)
    for n in range(N+1):
        x=apply(A[1],T[1][n]);axpy(x,apply(A[2],T[2][n]))
        if drazin is None:
            rem=apply(proj,x)
            assert not any(rem),(n,[(i,v)for i,v in enumerate(rem)if v][:6])
        T[0][n]=apply(proj,T[0][n])
        axpy(T[0][n],apply(D,x),-1)
        r=apply(A[0],T[0][n]);axpy(r,x)
        assert not any(r)
    groups=defaultdict(lambda:[O]*(N+1))
    for (idx,j,k),p in pairs.items():
        for i,v in enumerate(p):
            if v:
                for n in range(N+1-i):groups[idx][i+n]+=T[j][n][k]*v
    pref=[8*v for v in expgen(lambda j:2**j+(-6)**j-(-7)**j,N)]
    out={idx:mult(pref,[decode(x) for x in row])for idx,row in groups.items()}
    return out

def finish(make_rows=False):
    t=make() if make_rows else loadrows()
    F=final_system()
    groups=result(F,t)
    total=[s.expand(sum(v))for v in zip(*groups.values())]
    out=dict(scope='K3q;4 FAf I=(7,15^k), p=(0,2,3) only. Includes full Born prefactor.',
        records={str(v[0][-1]):len(v)for v in data((0,2,3)).values()},powers=list(range(-5,2)),
        by_group_b=groups,b=total,epsilon=[(-1)**(1+i)*v for i,v in enumerate(total)])
    print('total',total,flush=True)
    (results/'v20jbeam3.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    finish('--reuse' not in sys.argv)
