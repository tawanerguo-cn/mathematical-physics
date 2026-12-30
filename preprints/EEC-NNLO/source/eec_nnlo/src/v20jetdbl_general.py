"""Contract the last ray before evaluating iterated integrals."""
from v20jetdbl_general_prepare import *
from collections import Counter
from v20jetdbl_terminal import expr,end
import v20jetdbl_terminal as terminal_hpl
from v20jetind_exact import periods

def _split(h,n):
    H=h.tolist()
    for j in range(h.ncols()//n):yield Mat([w[j*n:(j+1)*n]for w in H])
def _stack(T):
    return join(*[M.transpose()for M in T]).transpose()
def primitives(L,h):
    V=list(_split(h,L.n))
    if L.r1:u=V.pop()*L.P1
    else:u=zero(h.nrows(),L.n)
    u-=sum(V,zero(h.nrows(),L.n))*L.D1
    start=u+V[0]*L.D0
    return start,[M+u*T for M,T in zip(V,L.M)]

def _products(base,M,k,left=True):
    for i in range(k):
        if left:base=join(*[base*x for x in M])
        else:base=_stack([x*base for x in M])
    return base
def digits(n,l,m):
    w=[]
    for j in range(l):
        n,d=divmod(n,m);w.append(d)
    return tuple(w)
def contract(L,C,Z,h,m=None,show=False,prim=None):
    K=h.nrows()-1
    if m is None:m=K-next((i for i,row in enumerate(h.tolist())if any(row)),K)
    const,head=primitives(L,h)if prim is None else prim
    if not(0<=m<=Z.N):raise ValueError(('insufficient incoming period weight',m,Z.N))
    out=defaultdict(Q)
    def absorb(D,leftlen,rightlen,ps,zs):
        for i,row in enumerate(D.tolist()):
            l,e=divmod(i,len(ps));p=ps[e]
            for j,c in enumerate(row):
                if not c:continue
                r,t=divmod(j,len(zs));z=zs[t]
                t=p+Z.w[z]+leftlen+rightlen
                if t>K:continue
                u=(l%len(head),)+digits(l//len(head),leftlen-1,L.s)if leftlen else ()
                w=digits(r,rightlen,L.s)[::-1]
                out[t,u+w,z]+=c
    absorb(const*C,0,0,list(range(K+1)),list(range(Z.r)))
    H=[V.tolist()for V in head];Cv=C.tolist()
    minp=min((i for mtx in H for i,row in enumerate(mtx)if any(row)),default=K+1)
    startp=next((i for i,row in enumerate(const.tolist())if any(row)),K+1)
    if min(startp,minp)<K-m:raise ValueError(('insufficient terminal weight',m,K-min(startp,minp)))
    for length in range(1,m+1):
        if length+minp>K:break
        nl=(length+1)//2;nr=length-nl
        ps=list(range(minp,K+1-length))
        zs=[i for i,w in enumerate(Z.w)if w+minp+length<=K]
        left=_products(Mat([M[i]for M in H for i in ps]),L.M,nl-1)
        right=_products(Mat([[row[i]for i in zs]for row in Cv]),L.M,nr,False)
        absorb(left*right,nl,nr,ps,zs)
    E={k:v for k,v in out.items()if v}
    if show:print('words',len(E),Counter(i for k,w,z in E for i in w),flush=True)
    return E
def audit(L,C,Z,h,m=None,show=True):
    out=contract(L,C,Z,h,m,show)
    A=roots(L)
    print('alphabet',A)
    print('samples',[(k,tuple(A[i]for i in w),z,str(t))for(k,w,z),t in out.items()if any(A[i]not in (0,1,-1)for i in w)][:5])
    return out
@lru_cache(None)
def _periods(n):return periods(n)
def reduce_words(T,A,Z,K,show=False,check=True,details=None):
    used={i for k,w,z in T for i in w}
    unknown={i for i in used if A[i]not in (0,1,-1)}
    m=max((len(w)for _,w,z in T),default=0)
    direct=all(A[i]in (0,-1,Q(-1,2))for i in used)
    reverse=all(A[i]in (0,-1,-2)for i in used)
    if m>6 or (unknown and not (direct or reverse)):
        from v20jetdbl_general_gpl import from_terms,linear
        rows=((k,tuple(linear(A[i])for i in w),sy.Rational(str(v))*Z.basis[z]) for (k,w,z),v in T.items())
        return from_terms(rows,K,check,details)
    if unknown:
        terminal_hpl.periods6=_periods(m)
        @lru_cache(None)
        def pull(w,u=()):
            if not w:return terminal_hpl.G(u)
            a=A[w[0]]
            t=-pull(w[1:],u+(0 if reverse else 1,))
            if not a:t+=pull(w[1:],u+(1 if reverse else 0,))
            if a in (-2,Q(-1,2)):t+=pull(w[1:],u+(2,))
            return t
        Y=[sy.S.Zero]*(K+1)
        for (k,w,z),v in T.items():
            h=pull(w[::-1])*(-1)**len(w) if reverse else pull(w)
            Y[k]+=expr(h)*sy.Rational(str(v))*Z.basis[z]
        if details is not None:details.update(roots=list(map(str,A)),active=[str(A[i])for i in sorted(used)],crossing_checks=0,words=len(T))
        return list(map(sy.expand,Y))
    terminal_hpl.periods6=_periods(m)
    Y=[sy.S.Zero]*(K+1)
    P=defaultdict(int)
    for (k,u,z),v in T.items():
        w=tuple((0,1,-1).index(A[i])for i in u)
        f=sy.Rational(str(v))*Z.basis[z]
        Y[k]+=expr(end(w))*f
        if check:
            for i,a in enumerate(w):
                if a==1:P[k,w[:i]]+=expr(terminal_hpl.G(w[i+1:]))*f
    residual={k:sy.expand(v)for k,v in P.items()if sy.expand(v)}
    if check:assert not residual,('nonremovable positive crossing',list(residual.items())[:2])
    out=[sy.expand(v)for v in Y]
    if check:assert not any(v.has(sy.I)for v in out)
    if show:print('letters',tuple(A[i] for i in sorted(used)),'crossing checks',len(P),flush=True)
    if details is not None:details.update(roots=list(map(str,A)),active=[str(A[i])for i in sorted(used)],crossing_checks=len(P),words=len(T))
    return out
def close(L,C,Z,h,m=None,show=False,check=True,details=None):
    T=contract(L,C,Z,h,m,show)
    return reduce_words(T,roots(L),Z,h.nrows()-1,show,check,details)
def sample_test():
    P=load(sample);report={}
    V=close(*P,show=True,details=report)
    A=normalise(V,5)
    data=json.loads((results/'v20jthirteen_FFF.json').read_text(encoding='utf8'))
    tab,=[r for r in data['rows'] if r['edges']==[2]and r['J']==[6,14]]
    assert all(not sy.expand(A[k]-sy.sympify(tab['b'].get(str(k),'0')))for k in A)
    report.update(key=[tab['I'],tab['edges'],tab['J']],col=0,order=[4,1,9,3,0],raw=list(map(str,V)),
                  b={str(i):str(v)for i,v in A.items()if v},reference='v20jthirteen_FFF.json, id 119',verified=True)
    (results/'v20jetdbl_general_jr.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(report,flush=True)
if __name__=='__main__':sample_test()

