"""Exact weight-five transport on the t path and the y2 path."""
from collections import defaultdict
from itertools import product
import json
import sympy as s
from v20jetsquare_reduce import t_matrices,y_matrices,results
from v20jetone_exact import periods,kernel,mult,expgen

def outer(kind,G,N):
    A=t_matrices(kind)
    v=s.Matrix([1,1]if kind==7 else [1,0,1,0])
    assert A[0]*v==v and A[1].det()!=0
    out=[v]
    for n in range(1,N+1):
        f=s.zeros(len(v),1)
        for w in product((0,1),repeat=n-1):
            a=v
            for i in reversed(w):a=A[i]*a
            f+=G((0,)+w)*a
        out.append(f.applyfunc(s.expand))
    return out

def inner(G,N):
    _,A=y_matrices()
    v=s.Matrix([1,0,-1,0,0,0,0,0])
    assert A[1]*v==2*v and A[0].det()!=0
    R=[[s.zeros(len(v),1)for _ in range(N+1)]for _ in range(3)]
    R[1][0]=-v/2
    for n,i,K in kernel(A,G,N):R[i][n]=K*v
    inv=-A[0].inv()
    for k in range(N+1):
        for i in (1,2):R[i][k]=R[i][k].applyfunc(s.expand)
        R[0][k]=(inv*(A[1]*R[1][k]+A[2]*R[2][k])).applyfunc(s.expand)
    return R

def norm(kind,N):
    z=8 if kind==7 else 2
    g=expgen((lambda j:(-6)**j+2*(-4)**j-(-1)**j-2*(-8)**j) if kind==7 else
             (lambda j:(-6)**j+(-4)**j+2**j-(-8)**j-(-3)**j),N)
    return mult(g,[s.Rational(4,3)*sum((-1)**i*(-z)**(j-i)for i in range(j+1))for j in range(N+1)])

def solve():
    D=json.loads((results/'v20jetsquare_rows.json').read_text(encoding='utf-8'))
    N=D['cap']-1
    G=periods(N);Y=inner(G,N)
    T={a:outer(a,G,N)for a in (7,13)}
    P={a:norm(a,N)for a in (7,13)}
    def blank():return [s.S.Zero]*(N+1)
    ans=defaultdict(blank)
    for i,c,j,h,l,poly in D['rows']:
        a=D['audit'][str(i)]['I'][0]
        u=[r[j]for r in T[a]]
        if a==7:u=mult(u,[r[l]for r in Y[h]])
        else:assert h==l==-1
        v=mult(u,list(map(s.Rational,poly))+blank())
        for k,w in enumerate(v):ans[i,c][k]+=w
    by=defaultdict(dict);total=[blank()for _ in range(5)]
    sub={a:[blank()for _ in range(5)]for a in (7,13)}
    for (i,c),row in sorted(ans.items()):
        a=D['audit'][str(i)]['I'][0]
        V=mult(P[a],row)
        by[i][c]=V
        for j,w in enumerate(V):
            total[c][j]+=w;sub[a][c][j]+=w
    def decimal(v):return [str(s.N(x,31))for x in v]
    bnum=[decimal(v)for v in total]
    out=dict(scope='K3q;4 squared three-leg mass with one or two 15 denominators. Global prefactor included.',
             colors=['FFF','FFA','FAA','FFf','FAf'],powers=list(range(-4,N-3)),audit=D['audit'],
             b=total,b_numbers=bnum,epsilon=[[w*(-1 if j%2 else 1)for j,w in enumerate(v)]for v in total],
             by_group_b=by,by_group_numeric={i:{c:decimal(v)for c,v in row.items()}for i,row in by.items()},
             by_cluster_b=sub)
    (results/'v20jetsquare_answer.json').write_text(json.dumps(out,default=str,indent=1)+'\n',encoding='utf-8')
    for c,v in enumerate(total):print(c,v,flush=True)
    assert not any(z.free_symbols for V in by.values()for U in V.values()for z in U)
if __name__=='__main__':solve()
