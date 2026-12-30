"""Classify and evaluate the residual RV two-variable logarithmic integrals."""
from v20backrv_sum import *
from v20backrv_wide import beta_steps
from v20backexc_canon import substitutions,poles,powers
from v20backbeta import plus,scale,axpy
from v20treecalc import action,mzv
from v20rayform import Mat,Set,add,eye,ring,fkey
from flint import fmpq_series as Series,ctx
from v20backexc import gamma_pref
import sympy as sy
N=5

def forms(x):
    R,p=init(x)
    nu=R.nvars()+len(p)
    A=list(zip((*R.gens(),*p),map(tuple,np.identity(nu,dtype=int).tolist())))
    def rec(A,d,L,width=1):
        if d==2:
            yield tuple(L),{str(p):v for p,v in A},width
            return
        for v,M,D in beta_steps(A,d,nu):
            yield from rec(D,d-1,L+[M],width*v)
    return rec(A,R.nvars(),[])
def exceptional(x):
    if x["i"]!=943:return
    R,p=init(x)
    a,v,c,d,b=R.gens()
    if p[2]!=1+a+b:return
    assert p[3]==p[2]*(1+v*(c+d)+c)+(a+b)*d
    assert p[4]==1 or p[4]==d
    a,v,c,d,b,r,y,D,K,H=map(tuple,np.identity(10,dtype=int).tolist())
    if p[4]!=1:d=plus(d,H)
    tau=minus(plus(c,d),v)
    T=plus(plus(D,K),tau)
    L=((a,b),(v,scale(plus(v,K),-1)),(tau,scale(plus(plus(K,v),tau),-1)))
    C=(minus(minus(tau,plus(a,b)),T),d,T,scale(v,-1),scale(tau,-1))
    yield L,C,1
def choices(x):
    yield from exceptional(x)
    seen=set();other=set()
    for L,D,width in forms(x):
        names=tuple(sorted(D))
        if names in other:continue
        try:
            alt=substitutions(names)
        except AssertionError:
            other.add(names);continue
        nu=len(next(iter(D.values())))
        for m,shifts in alt:
            F=[(0,)*nu]*5
            for name,(a,b,k)in zip(names,shifts):
                v=D[name]
                F[0]=axpy(F[0],v,a)
                F[1]=axpy(F[1],v,b)
                if k is not None:F[k]=plus(F[k],v)
            K=L,tuple(F),width
            if K in seen:continue
            seen.add(K)
            yield K

def missing(a,b):
    tbl=json.loads(gzip.decompress(filename('int_%s_%s_5_5.json.gz'%(a,b)).read_bytes()))
    need={(i,tuple(r))for i,r in tbl['failed']}
    for obj in read5(a,b):
        if (obj['i'],tuple(obj['r']))in need:yield obj
def classify(a,b):
    t=time.perf_counter()
    for obj in missing(a,b):
        paths=choices(obj)
        ok=next(paths,None)
        print(obj['i'],obj['r'],'ok' if ok else 'miss',
           '' if ok else {tuple(sorted(D))for L,D,width in forms(obj)},round(time.perf_counter()-t,2),flush=True)
def slope(obj,seed):
    V=np.array(directions('RV')[obj['i']][-1])
    S=np.array(degree()[obj['i']][1]);r=obj['r']
    g=projection(V[r],S[r],1,5,seed)
    return tuple(int(k<2)+g[k]for k in obj['cols'])+(-3,-4,1,-2,-2)
@lru_cache(None)
def degree():return degrees('RV')

def choose(obj,seed):
    A=slope(obj,seed)
    for L,C,width in choices(obj):
        s,t=powers(L,C,A)
        if all(poles(s,t)):return L,C,s,t,width
def bfact(a,c):
    one=Series([1],prec=N+1);b=Series([0,1],prec=N+1)
    @lru_cache(None)
    def f(n,h,inv):
        if n>0:t=prod((j+h*b for j in range(1,n)),start=one)
        else:t=prod((j+h*b for j in range(n,0)),start=one)*h
        return t.inv()if ((n>0)==inv) else t
    @lru_cache(None)
    def beta(m,n):
        shift=1-int(m<=0)-int(n<=0)+int(m+n<=0)
        assert shift>=0
        return (b**shift)*f(m,a,False)*f(n,c,False)*f(m+n,a+c,True)
    return beta
def evaluate(obj,seed=101,alt=False,show=False,lower=0):
    ctx.cap=max(10,ctx.cap)
    opt=choose(obj,seed)
    if opt is None:return
    L,C,s,t,width=opt
    B=[bfact(a,c)for a,c in s]
    b=Series([0,1],prec=N+1)
    X,Y=ring().gens()[:2]
    factors=(X,Y,1+X,1+Y,1+X+Y)
    D={}
    for f,a in zip(factors,t):add(D,f,eye(1),a)
    K=Set(D);ids=[K.lookup[fkey(f)]for f in factors]
    T=defaultdict(dict)
    for c,j,P,Q1 in obj['rows']:
        E=T[c]
        for m,a,u in P:
            pairs,f=powers(L,C,tuple(m+Q1))
            assert all(int(v)==v for v in (*sum(pairs,()),*f))
            f=tuple(map(int,f));pairs=[tuple(map(int,z))for z in pairs]
            w=Q(a,u*width)*(b**j)
            for beta,p in zip(B,pairs):w*=beta(*p)
            z=[0]*len(ids)
            for i,h in enumerate(ids):z[h]=f[i]-int(i<2)
            z=tuple(z);E[z]=E.get(z,0)+w
    out={}
    for c,E in T.items():
        assert all(w.prec>N for w in E.values())
        V={z:Mat([[w[i]]for i in range(N+1)]) for z,w in E.items() if w}
        U=action(D,V,(1,0)if alt else (0,1),mzv(N),N,show)
        n=len(obj['cols']);assert n==len(B)+2
        assert not any(U[:n-lower]),(obj['i'],c,U)
        for k in range(-lower,1):
            assert sy.sympify(U[n+k]).is_rational,(obj['i'],c,U)
            if U[n+k]:out[c,k]=Q(str(U[n+k]))
    return out
def run_extra(a,b):
    t=time.perf_counter();z=[]
    for obj in missing(a,b):
        vals=[]
        for seed in [101,211]:
            r=evaluate(obj,seed)
            if r is None:break
            vals.append([[c,k,str(q)]for (c,k),q in sorted(r.items())])
        if len(vals)==2:
            z.append([obj['i'],obj['r'],obj['cols'],vals])
        print(obj['i'],obj['r'],round(time.perf_counter()-t,2),vals,flush=True)
    filename('extra_%s_%s.json'%(a,b)).write_text(json.dumps(z,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    guard(890)
    if 'list'in sys.argv:classify(*map(int,sys.argv[2:]))
    else:run_extra(*map(int,sys.argv[1:]))
