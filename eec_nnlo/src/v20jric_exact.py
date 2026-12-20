"""Extend the existing weight-five end moments to weight six for i1.
Output is A3_RV_b before the factor 16.
"""
from v20jric_reduce import *
from v20rvjet_ifinal import boundary_seed
from v20rvjet_afinal import inv,split,assemble
from v20jetone_exact import periods
from math import factorial
import os

@lru_cache(None)
def alternating6():return periods(6)
@lru_cache(None)
def letter(w):
    if not w:return s.S.One
    n=len(w);G=alternating6();l=s.log(2)
    out=s.S.Zero
    f=(-1,1,0)
    for p in range(n+1):
        if any(i!=1 for i in w[:p]):break
        for h in range(p,n+1):
            if any(i!=0 for i in w[h:]):continue
            coeff=l**p*(-l)**(n-h)/(factorial(p)*factorial(n-h))
            for k in range(p,h+1):
                L=G(tuple(f[i]for i in w[p:k]))
                for r in range(k,h+1,2):
                    if any(i!=2 for i in w[k:r]):break
                    Z=G(tuple(-f[i]for i in w[r:h][::-1]))*sign(h-r)
                    arc=sign((r-k)//2)*s.pi**(r-k)/factorial(r-k)
                    out+=L*coeff*arc*Z
    return s.expand(out)
def high6(j,level=6):
    F,Y=boundary_seed(j,True)
    M=tuple(map(mat,F));d=M[0].nrows()
    A,P=inv(M[0]);B,H=inv(M[1])
    seed=split(Y[level])
    reg0=[defaultdict(lambda:Mat(d,1))for _ in range(3)]
    for n in range(level):
        for c0,x in split(Y[level-n-1]).items():
            for w in product(range(3),repeat=n):
                z=x
                for k in reversed(w):z=M[k]*z
                if not z:continue
                for i in range(3):
                    p=letter((i,)+w)
                    if p:reg0[i][c0*p]+=z
    endpoint=defaultdict(lambda:Mat(d,1));endpoint.update(seed)
    for i in range(3):
        for term,z in reg0[i].items():endpoint[term]+=M[i]*z
    assert all(not P*w for w in seed.values()),('t=0',j,level)
    e1=split(assemble(endpoint,d))
    assert all(not H*w for w in e1.values()),('t=1',j,level)
    for term,z in seed.items():reg0[0][term]+=A*z
    for term,z in e1.items():reg0[1][term]-=B*z
    v=[assemble(g,d)for g in reg0]
    assert sum((F[i]*v[i]for i in range(3)),s.zeros(d,1)).applyfunc(s.expand).is_zero_matrix
    return v[0].col_join(v[1]).col_join(v[2])
def kernel_path(j):return results/f'v20jric_K{j}.json'
@lru_cache(None)
def kernel6(j):
    path=kernel_path(j)
    if path.exists():
        return tuple(tuple(s.sympify(t)for t in row)for row in json.loads(path.read_text(encoding='utf8')))
    source=results/f'v20rvjet_icore_K{j}.json'
    if source.exists():
        K=[s.Matrix(list(map(s.sympify,t)))for t in json.loads(source.read_text(encoding='utf-8'))]
        assert len(K)==6
        K.append(high6(j))
    else:K=[high6(j,k)for k in range(7)]
    path.write_text(json.dumps([list(map(str,row))for row in K],separators=(',',':'))+'\n',encoding='utf-8')
    return tuple(map(tuple,K))
def contribution(c,E,j):
    K=kernel6(j)
    obj=json.loads(path0(c,E,j).read_text(encoding='utf-8'))
    out=[[]for _ in range(8)]
    for i,g,V in obj['rows']:
        A=reg(tuple(g))
        for n,w in enumerate(V):
            v=s.Rational(w)
            if not v:continue
            assert n>=1,(c,E,j,n)
            for q in range(8-n):
                out[n+q].append(v*sum(A[u]*K[q-u][i]for u in range(q+1)))
    return [s.expand(s.Add(*q))for q in out]
def run():
    t=time.time()
    for j in range(3):
        K=kernel6(j)
        print('moments',j,len(K),len(K[0]),round(time.time()-t,2),flush=True)
    bas=json.loads((results/'v20jric_reps.json').read_text(encoding='utf8'))
    total={c:[s.S.Zero]*8 for c in ('FFF','FFA','FAA')}
    terms=[];allkeys=[]
    for c,E,row in bas:
        if not all(path0(c,E,j).exists()for j in range(3)):continue
        z=[contribution(c,E,j)for j in range(3)]
        V=[s.expand(sum(k))for k in zip(*z)]
        for col,scale in row:
            g=s.Rational(scale);value=[s.expand(g*v)for v in V]
            assert not any(t.free_symbols for t in value),(col,E,value)
            name='v20jric_'+col+'_'+'_'.join(map(str,E))+'_cut1.json'
            (results/name).write_text(json.dumps({j-6:str(x)for j,x in enumerate(value)},indent=1)+'\n',encoding='utf-8')
            allkeys.append([col,E,[0,1,3,7,15]])
            for i,v in enumerate(value):total[col][i]+=v
            terms.append(dict(color=col,E=E,A3_RV_b={k-6:v for k,v in enumerate(value)},
                              det_b={2-j:[s.expand(g*v)for v in T]for j,T in enumerate(z)}))
        print('contribution',c,E,[str(s.N(v,7))for v in V],round(time.time()-t,2),flush=True)
    V={c:{i-6:s.expand(v)for i,v in enumerate(t)}for c,t in total.items()}
    d=dict(scope='N=013715, i1 descendant only. Original labels. b=-epsilon. A3_RV before factor 16. Other descendants not included.',
           complete=len(terms)==sum(len(t)for c,e,t in bas),powers=list(range(-6,2)),families=allkeys,terms=terms,
           A3_RV_b=V,numbers={c:[str(s.N(v,33))for v in q.values()]for c,q in V.items()})
    (results/'v20jric_answer.json').write_text(json.dumps(d,indent=1,default=str)+'\n',encoding='utf-8')
if __name__=='__main__':run()
