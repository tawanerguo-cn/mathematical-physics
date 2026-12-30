"""Separate all kinematic monomials which rescale the loop parameters."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(880)
    assert guard.keep
from v20backm2_plan import *
from flint import fmpq_mat


def head(u):
    obj=json.loads(gzip.decompress((results/f'v20backm2_gap{u}.gz').read_bytes()))
    return [(n,tuple(S),tuple((i,j,tuple(y))for i,j,y in A))for n,S,A in obj['head']],obj['rows']


def header(u):
    with gzip.open(results/f'v20backm2_gap{u}.gz','rb')as fp:
        a=fp.read(32768).split(b',"rows":')[0]+b'}'
    return [(n,tuple(S),tuple((i,j,tuple(y))for i,j,y in A))for n,S,A in json.loads(a)['head']]


@cache
def split(n,S,A):
    # rows: phi_i+phi_j-alpha = -label_ij ; phi_i=0 for i in S.
    W=[[*eps(n,i),0,*z]for i in S]
    W.extend([*plus(eps(n,i),eps(n,j)),-1,*scaled(y,-1)] for i,j,y in A)
    R,rank=fmpq_mat([t[:n+1]for t in W]).transpose().rref()
    assert rank==n+1
    ids=[next(j for j,v in enumerate(t)if v)for t in R.tolist()]
    T=fmpq_mat([W[i][:n+1]for i in ids]).solve(fmpq_mat([W[i][n+1:]for i in ids])).tolist()
    assert all(x==int(x)for t in T for x in t)
    sol=tuple(tuple(map(int,t))for t in T)
    rem=tuple((i,j,diff(plus(y,sol[i],sol[j]),sol[n]))for i,j,y in A)
    return sol,rem


def profile(u):
    tags,rows=head(u)
    nrow=Counter(w[0]for w in rows)
    for k,G in enumerate(tags):
        if not nrow[k]:continue
        s,t=split(*G)
        print(k,nrow[k],G[:2],[(i,j,name(y))for i,j,y in G[2]],'fix',name(s[-1]),'free',[(i,j,name(y))for i,j,y in t if any(y)])
    print('total',u,len(tags),len(rows))


if __name__=='__main__':
    import sys
    for u in map(int,sys.argv[1:]):profile(u)
