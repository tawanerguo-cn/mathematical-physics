"""Check both endpoint reductions beyond the production truncation.
The synthetic scalar has a double T_3 pole and a 1/s12 denominator.
It saturates the angular denominator bound at order z^1.
"""
from collections import defaultdict
from v20r00_box import color,Pack,persist,results,Poly,angular,groups,sy
from v20r00_diag import Diag,faces2
from v20r00_fast import push
from v20r00_chart import best
from v20rfguard import guard

def probe(i):
    N,E=list(groups())[i]
    n=1
    p=(-2,0,0,-1,0,0,0,0,0,0)
    T={(0,p,(0,0,0,0),2):Poly([1])}
    ang=angular(N,p,3)
    assert max(w.v.degree()for w in ang.values())==3
    if i==61:
        Z={j:sy.sympify(q)for j,q in color(N,E,T,n).items()}
    else:
        assert i==57
        faces=list(faces2(N,T,n));Z=defaultdict(int)
        for side in range(2):
            B=Diag(N,E,side)
            y,_=push(B.D,B.project(faces,side,n),B.path,matched=True)
            for j,v in y.items():Z[j]+=sy.sympify(v)
    _,_,piv,path=best(N,E)
    U=Pack(N,E,piv,7)
    A=U.packed(T,n)
    out,_=push(U.D,A[0,n],path)
    diff={j:sy.expand(Z.get(j,0)-sy.sympify(out.get(j,0)))for j in set(Z)|set(out)}
    assert not any(diff.values()),diff
    return dict(group=i,n=n,N=N,angular_terms=len(ang),denominator_degree=3,
                direct_path=path,coefficients=out,difference=[])

if __name__=='__main__':
    guard(850)
    out=dict(scope='Synthetic scalar checks only. Strip z^(1+b).',
             input='T3^-2 s12^-1 Gamma(2-b) F^(b-2), four edges, unit numerator.',
             checks=[probe(i)for i in (61,57)])
    print(out)
    persist(results/'v20r00_extensions.json',out)
