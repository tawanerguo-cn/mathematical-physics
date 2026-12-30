"""Canonical K at t=0,1 with the additional apparent pole t=1/2."""
from v20rvjet_ibnd import *
from v20rvjet_ibnd import seed as boundary_seed
from math import factorial
@lru_cache(None)
def Ghalf(w):
    if not w:return s.S.One
    n=len(w);G=alternating5()
    l=s.log(2)
    out=s.S.Zero
    f=(-1,1,0)
    for p in range(n+1):
        if any(i!=1 for i in w[:p]):break
        for h in range(p,n+1):
            if any(i!=0 for i in w[h:]):continue
            coeff=l**p*(-l)**(n-h)/(factorial(p)*factorial(n-h))
            for k in range(p,h+1):
                left=G(tuple(f[i]for i in w[p:k]))
                for r in range(k,h+1,2):
                    if any(i!=2 for i in w[k:r]):break
                    right=G(tuple(-f[i]for i in w[r:h][::-1]))*sign(h-r)
                    arc=sign((r-k)//2)*s.pi**(r-k)/factorial(r-k)
                    out+=left*coeff*arc*right
    return s.expand(out)
def high(j,cap=5):
    F,Y=boundary_seed(j,True)
    M=tuple(map(mat,F));d=M[0].nrows()
    A,P=inv(M[0]);B,H=inv(M[1])
    rows=[]
    print('seed ready',j,flush=True)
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
                        p=Ghalf((i,)+w)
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
        assert sum((F[i]*v[i]for i in range(3)),s.zeros(d,1)).applyfunc(s.expand).is_zero_matrix
        print('high',j,level,flush=True)
        rows.append(v[0].col_join(v[1]).col_join(v[2]))
    return rows

def grab(j):
    P=results/f'v20rvjet_icore_K{j}.json'
    if P.exists():
        return [s.Matrix([s.sympify(v)for v in X])for X in json.loads(P.read_text(encoding='utf-8'))]
    X=high(j)
    P.write_text(json.dumps([[str(v)for v in w]for w in X])+'\n',encoding='utf-8')
    return X
if __name__=='__main__':
    S=defaultdict(list)
    for j in (1,0,2):
        K=grab(j)
        for e in (7,14):
            tag='icut'+str(e)
            if not path(tag,j).exists():continue
            ans=compute(tag,j,K)
            S[tag].append(ans)
            print(j,tag,{i:v.evalf(15)for i,v in ans.items()},flush=True)
    for tag,v in S.items():
        if len(v)==3:save(tag,merge(*v))

