"""Exact alternating Euler moments of the last t-system."""
from v20rvjet_aper import *
from flint import fmpq_poly as Poly
@lru_cache(None)
def Gt(w):
    return s.expand(sign(len(w))*alternating5()(tuple(1-i for i in w[::-1])))
@lru_cache(None)
def alternating5():return alternating(5)
def inv(A):
    p=A.minpoly();i=next(j for j,v in enumerate(p.coeffs())if v)
    x=Poly([0,1])
    g=Poly(p.coeffs()[i:])
    I=eye(A.nrows())
    if g.degree()==0:return 0*I,I
    d,h,w=(x**(i+1)).xgcd(g)
    t=(x**i*h)%p
    M=0*I
    for c in reversed(t.coeffs()):M=M*A+I*c
    return M,I-M*A
def split(V):
    n=V.rows
    D=defaultdict(lambda:Mat(n,1))
    for i,v in enumerate(V):
        for x in s.Add.make_args(s.expand(v)):
            if not x:continue
            c,r=x.as_coeff_Mul()
            D[r][i,0]+=Q(str(c))
    return D
def assemble(D,d):
    return sum((a*sym(v)for a,v in D.items()),s.zeros(d,1)).applyfunc(s.expand)
def high(j,cap=5):
    E,Y=boundary(j)
    M=E.M[2];d=M[0].nrows()
    A,P=inv(M[0]);B,H=inv(M[1])
    rows=[]
    for level in range(cap+1):
        seed=split(Y[level])
        reg0=[defaultdict(lambda:Mat(d,1))for _ in range(3)]
        for n in range(level):
            for c0,x in split(Y[level-n-1]).items():
                for w in product(range(3),repeat=n):
                    z=x
                    for k in reversed(w):z=M[k]*z
                    if not z:continue
                    for i in range(3):
                        p=Gt((i,)+w)
                        if p:reg0[i][c0*p]+=z
        endpoint=defaultdict(lambda:Mat(d,1));endpoint.update(seed)
        for i in range(3):
            for term,z in reg0[i].items():endpoint[term]+=M[i]*z
        assert all(not P*w for w in seed.values()),('t=0',j,level)
        e1=split(assemble(endpoint,d))
        assert all(not H*w for w in e1.values()),('t=1',j,level,[(term,(H*w).tolist()[:5])for term,w in e1.items()if H*w])
        for term,z in seed.items():reg0[0][term]+=A*z
        for term,z in e1.items():reg0[1][term]-=B*z
        v=[assemble(t,d)for t in reg0]
        assert sum((E.T[i]*v[i]for i in range(3)),s.zeros(d,1)).applyfunc(s.expand).is_zero_matrix
        rows.append(v[0].col_join(v[1]).col_join(v[2]))
    return rows
def compute(tag,j,K):
    terms=readstash(tag,j)
    ans=defaultdict(lambda:s.S.Zero)
    for (i,g),v in terms.items():
        for n,r in enumerate(v.coeffs()):
            if not r:continue
            assert n>=8-len(K),(n,len(K))
            for h in range(8-n):
                ans[n+h-6]+=s.Rational(str(r))*sum(reg(g)[l]*K[h-l][i]for l in range(h+1))
    return {k:s.expand(u)for k,u in ans.items()}
def kernel_file(j):return results/f'v20rvjet_abox_K{j}.json'
def table(j):
    path=kernel_file(j)
    if path.exists():
        return [s.Matrix([s.sympify(v)for v in X])for X in json.loads(path.read_text(encoding='utf-8'))]
    K=high(j)
    path.write_text(json.dumps([[str(v)for v in w]for w in K])+'\n',encoding='utf8')
    return K
if __name__=='__main__':
    t=time.time()
    tags=sys.argv[1:]or ['one']
    parts0=defaultdict(list)
    for j in range(3):
        K=table(j)
        for tag in tags:
            d=compute(tag,j,K)
            print('component',tag,j,{i:v.evalf(17)for i,v in d.items()},'elapsed',time.time()-t,flush=True)
            parts0[tag].append(d)
    for tag in tags:save(tag,merge(*parts0[tag]))
