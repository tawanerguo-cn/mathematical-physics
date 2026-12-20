"""Split jet single-gap source compiler with a common b,eta denominator."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
import v20backgap01 as gap
from v20rvjet_rat import R,b as b0,Q,P,ctx
from flint import fmpq_mpoly_ctx as MC
from v20input import results
from functools import lru_cache
from collections import Counter,defaultdict
from math import prod
import time,json,gzip,sys
ctx.threads=1
M=MC.get(('b','eta'));b,e=M.gens()
zero=M.constant(0);one=M.constant(1)
def lift(p):
    if isinstance(p,P):return M.from_dict({(i,0):v for i,v in enumerate(p.coeffs())if v})
    return M.constant(p)
def poch(k,t):
    if k>0:return prod((t+i for i in range(1,k)),start=one),one
    return one,prod((t+i for i in range(k,1)),start=one)
def G(N,D):
    V=[poch(*pair)for pair in N]+[poch(*pair)[::-1]for pair in D]
    p,q=(prod(t)for t in zip(*V))
    assert q
    z=p.gcd(q)
    return p//z,q//z
def getouter(A):
    z,m=A
    return G([(1+z,b+e),(2+m,2*b),(-2-z-m,-2*b-e)],[(-z,-e),(-1-m,-b),(3+z+m,3*b+e)])
def getbeta(A):
    r,t=A
    return G([(r,-e),(-r-t,2*b+2*e)],[(-t,2*b+e)])
def normalize(R0):
    D=one
    for p,q in R0.values():
        D=D*(q//q.gcd(D))
        D=D//M.constant(D.leading_coefficient())
    return D,{i:p*(D//q)for i,(p,q) in R0.items()}

@lru_cache(None)
def angular(key):
    x,y,z,l,i,j,e0,c=key
    A={}
    m=x+y+l+e0+c
    for (dx,dy,dz,dm),w in gap.tensor(l,i,j).items():
        for (tag,a0,a1,u,f),fac in gap.red(x+dx,y+dy,e0,c).items():
            _,V=gap.evaluate(tag,a0,a1)
            for (v,h),val in V.items():
                g=(tag,f,h,gap.add(u,v),z+dz,m+dm)
                A[g]=A.get(g,R())+val*w*fac
    return {g:v for g,v in A.items()if v}

def raw(k,select=None):
    for order,t,c,j,v,w in map(json.loads,gzip.open(results/'v20backfan_split.jsonl.gz')):
        if order==k and (select is None or c in select):
            yield t,c,j,tuple(v[:6]+v[12:14]),tuple(v[6:12]),tuple(v[14:]),w

def build(k,selection=None):
    start=time.time()
    stats=lambda *a:print(*a,round(time.time()-start,2),flush=True)
    # Symmetrized physical orientation. Mirrored X logarithms are separate.
    A=defaultdict(lambda:P([0]));axes=set()
    for mirror,c,j,u,p,r,w in raw(k,selection):
        A[c,j,u,p,r]+=P([Q(a)for a in w])
        axes.add(r)
    stats('source',k,len(A))
    Dp,V=normalize({a:getbeta(a)for a in sorted(axes)})
    B=defaultdict(lambda:zero)
    for (c,j,u,p,r),val in A.items():
        if val:B[c,u,p]+=lift(val)*V[r]*e**j
    del A
    B={i:val for i,v in B.items()if (val:=v%(e**4))}
    stats('p integrated',len(B),Dp.factor())
    A0=sorted({u for c,u,p in B})
    A1={i:angular(i)for i in A0}
    Ao=set((z,m)for v in A1.values()for tag,f,h,r,z,m in v)
    Do,U=normalize({i:getouter(i)for i in Ao})
    D0=P([1])
    for m in A1.values():
        for w in m.values():
            D0=D0*(w.v//D0.gcd(w.v));D0/=D0.leading_coefficient()
    F={}
    for i,V in A1.items():
        S=defaultdict(lambda:zero)
        for (tag,f,h,r,z,m),w in V.items():
            S[tag,f,h,r]+=lift(w.u*(D0//w.v))*U[z,m]
        F[i]=[(tag,f,h,r,x%(e**4))for (tag,f,h,r),x in S.items()if x]
    D=Dp*Do*lift(D0)
    stats('scale',D.factor(),sum(map(len,F.values())))
    out=defaultdict(lambda:zero)
    it=0
    for (c,u,p),v in B.items():
        V0=gap.swap(p)
        for tag,f,h,r,x in F[u]:
            pw=gap.mapx(gap.add(V0 if f else p,r))
            out[tag,c,h,pw]+=x*v
            it+=1
    stats('combined',it,len(out))
    out={i:w for i,v in out.items()if (w:=v%(e**4))}
    stats('nonzero',len(out),Counter(k[0]for k in out))
    if selection is None:
        def coeff(v):return [[int(i),int(j),str(w)]for (i,j),w in v.terms()]
        path=results/f'v20backfan_splitpack_{k}.jsonl.gz'
        from v20input import save_lines
        def stream():
            yield ['D',coeff(D)]
            for key,v in sorted(out.items()):yield [*key,coeff(v)]
        save_lines(path,stream())
    return D,out
if __name__=='__main__':
    for k in sys.argv[1:]or ['3','2']:build(int(k))
