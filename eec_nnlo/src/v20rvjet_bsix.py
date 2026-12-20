"""Highest weight layer of a box, collected in a rational vector basis."""
from v20rvjet_bsys import *
from v20jetone_exact import periods
@lru_cache(None)
def alternating6():return periods(6)
@lru_cache(None)
def regular(w):return sign(len(w))*alternating6()(tuple(1-i for i in w[::-1]))
def weight_six(j,level=6):
    """Push the tangential seed as rational vectors, combining like constants first."""
    E,Y=boundary(j)
    M=E.M[2]
    d=M[0].nrows()
    A,P=inv(M[0])
    B,H=inv(M[1])
    D=[defaultdict(lambda:Mat(d,1)) for _ in range(3)]
    seed=split(Y[level])
    assert all(not P*z for z in seed.values())
    for n in range(level):
        for c,x in split(Y[level-1-n]).items():
            work={():x}
            for depth in range(n):
                work={(i,)+w:z for w,v in work.items() for i,T in enumerate(M) if (z:=T*v)}
            for w,v in work.items():
                for i in range(3):
                    for term in s.Add.make_args(s.expand(c*regular((i,)+w))):
                        if term:
                            a,z=term.as_coeff_Mul()
                            D[i][z]+=v*Q(str(a))
    endpoint=defaultdict(lambda:Mat(d,1))
    endpoint.update(seed)
    for i in range(3):
        for c,v in D[i].items():
            endpoint[c]+=M[i]*v
    assert all(not H*v for v in endpoint.values())
    for c,v in seed.items():
        D[0][c]+=A*v
    for c,v in endpoint.items():
        D[1][c]-=B*v
    for c in set().union(*D):
        assert not sum((T*R[c] for T,R in zip(M,D)),Mat(d,1))
    return s.Matrix.vstack(*(assemble(R,d) for R in D))



@lru_cache(None)
def kernel6(j,flip):
    K=table2(j,flip)
    name=results/f'v20rvjet_box_K{j}_{int(flip)}_6.json'
    if name.exists():
        A=s.Matrix([s.sympify(v) for v in json.loads(name.read_text(encoding='utf8'))])
    else:
        A=weight_six((j,int(flip)))
        name.write_text(json.dumps(list(map(str,A)))+'\n',encoding='utf-8')
    return K+[A]
if __name__=='__main__':
    t=time.time()
    for flip in (1,0):
        for j in range(3):
            K=kernel6(j,flip)
            print('six',j,flip,len(K),time.time()-t,flush=True)

