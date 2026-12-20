"""Join the two systems on the last C ray and integrate in the Euler alphabet."""
from v20endFAred import *
from v20jetmix_exact import encode,decode,O,sparse,advance,axpy,apply,N
from v20jetone_exact import periods,mult
from v20jetdbl_stage import gamma_ratio
from flint import fmpq_mpoly_ctx as Ring
from math import prod
import sympy as sy

def kron(A,B):
    t=A.nrows()
    d=B.nrows()
    R=Mat(t*d,t*d)
    for i,row in enumerate(A.tolist()):
        for j,x in enumerate(row):
            if not x:continue
            for p,line in enumerate(B.tolist()):
                for q,y in enumerate(line):
                    if y:R[i*d+p,j*d+q]=x*y
    return R

def addpoly(P,Q0):
    for i,u in enumerate(Q0):axpy(P[i],u)

def initial(Z,C,B):
    X=Z.expressions(C)
    Y=Z.expressions(B)
    T=[[O]*(len(X)*len(Y)) for _ in range(N+1)]
    for i,v in enumerate(X):
        for j,w in enumerate(Y):
            for e in sy.Add.make_args(sy.expand(v*w)):
                if not e:continue
                c,t=e.as_coeff_Mul()
                if t in Z.basis:
                    n=Z.w[Z.basis.index(t)]
                    if n<=N:T[n][i*len(Y)+j]+=encode(c*t)
    return T

@lru_cache(None)
def tail(external=False):
    tic=perf_counter()
    Z,_,A,C,E,B=layers(external)
    IQ,IR=eye(C.nrows()),eye(B.nrows())
    D={k:kron(A[k],IR)+kron(IQ,E[k]) for k in E}
    L=Stage(D,(1,))
    assert [str(pp(k))for k in L.keys]==['y','y + 1','2*y + 1']
    print('tail',external,L.n,L.r0,L.r1,round(perf_counter()-tic,2),flush=True)
    F=initial(Z,C,B)
    M=[sparse(k) for k in (L.M[0],-L.right,L.M[2])]
    G=periods(N)
    @lru_cache(None)
    def G0(w):return encode(G(tuple((0,1,-1)[i]for i in w)))
    print('periods',round(perf_counter()-tic,2),flush=True)
    H,X=advance(F,M,G0)
    P0,D0,P1,D1=map(sparse,(L.P0,L.D0,L.P1,L.D1))
    W=[[[O]*L.n for _ in range(N+1)]for k in range(L.q)]
    for j in range(N+1):
        J=apply(D1,H[j])
        for k in range(3):
            axpy(W[k][j],X[1][j],-1)
            axpy(W[k][j],J,-1)
        axpy(W[0][j],X[0][j])
        axpy(W[0][j],apply(D0,F[j]))
        axpy(W[2][j],X[2][j])
        if L.r1:axpy(W[3][j],apply(P1,H[j]))
        err=apply(P0,F[j])
        if L.r1:axpy(err,W[3][j],-1)
        for k in range(3):axpy(err,apply(sparse(L.M[k]),W[k][j]))
        assert not any(err)
    ms={}
    values=[]
    for k,T in enumerate(W):
        for j,row in enumerate(T):
            for i,poly in enumerate(row):
                if not poly:continue
                for m,v in poly.terms():
                    k0=(j,tuple(map(int,m)))
                    ix=ms.setdefault(k0,len(ms))
                    values.append((i+k*L.n,ix,v))
    Y=Mat(L.dim,len(ms))
    for i,j,v in values:Y[i,j]=v
    L.E=Y
    L.out=Y
    L.outconn={}
    print('Euler',len(ms),round(perf_counter()-tic,2),flush=True)
    return L,tuple(ms)

def coalesce(data,d):
    K=Ring.get(('y','b'))
    y,t=K.gens()
    atoms=(y,y+1,2*y+1)
    T=defaultdict(lambda:defaultdict(dict))
    for j,ex,i,r,c in data['rows']:T[j*d+r][tuple(ex)][0,i]=Q(c)
    @lru_cache(None)
    def den(p):
        return prod((a**s for a,s in zip(atoms,p) if s),start=K.constant(1))
    W={}
    wmin=99
    for i,A in T.items():
        base=[min(0,min(v))for v in zip(*A)]
        P=sum((den(tuple(k-l for k,l in zip(ex,base)))*K.from_dict(f) for ex,f in A.items()),K.constant(0))
        if not P:continue
        for j,a in enumerate(atoms):
            while base[j]<0:
                z,r=divmod(P,a)
                if r:break
                P=z
                base[j]+=1
        for (e,k),c in P.terms():
            key=(int(e)+base[0],base[1],base[2])
            if key not in W:W[key]=Mat(cap,d*12)
            W[key][int(k),i]+=c
            wmin=min(wmin,int(k))
    print('coalesce',len(W),wmin,flush=True)
    return W

def no_low(W,L):
    R=Reduction(L,cap-1)
    U=defaultdict(lambda:Mat(1,L.n))
    for d,y in W.items():
        assert not rows(y,[0])
        for i,n,(c,r) in R.split(d):
            if n==-1:U[i]+=rows(y,[1])*c
    print('low',[(i,[j for j,k in enumerate(Y.tolist()[0]) if k][:20])for i,Y in U.items()],flush=True)
    assert not any(U.values())

def integrate(index,color=4):
    tic=perf_counter()
    data=json.loads((results/f'v20endFAred_{index}_{color}.json').read_text(encoding='utf8'))
    Z,L,A,C,E,B=layers(index%1000==62)
    W=coalesce(data,B.nrows())
    L,ms=tail(index%1000==62)
    no_low(W,L)
    A=fast(W,L,True)
    assert list(A)==[()]
    R=defaultdict(lambda:O)
    from v20jetmix_exact import K
    for i,row in enumerate(A[()].tolist()):
        for (w,m),c in zip(ms,row):
            if c and i+w<cap:R[i+w]+=K.from_dict({m:c})
    H=[decode(R[i])for i in range(cap)]
    g=gamma_ratio((-2,),(1,),cap-1)
    Y=mult(mult(g,[4*(-1)**j for j in range(cap)]),H)
    print('K',index,color,Y,round(perf_counter()-tic,2),flush=True)
    assert not any(Y[:3]),Y
    name=f'v20endFAcore_{index}_{color}.json'
    powers=list(range(-7,2))
    out=dict(scope='No pole on leg 3. b=-epsilon, fully normalized K3q;4.',
        index=index,color=color,powers=powers,records=data['records'],b=list(map(str,Y)),
        epsilon=[str((-1)**(p%2)*v)for p,v in zip(powers,Y)])
    (results/name).write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    for idx in map(int,sys.argv[1:]):integrate(idx)
