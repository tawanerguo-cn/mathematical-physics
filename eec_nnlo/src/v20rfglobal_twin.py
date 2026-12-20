"""Finite all-N checks for the (13,14,15^k) root fibration.

No tables of the n=1 projected integrands or endpoint contractions are used.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from pathlib import Path
import json
from itertools import combinations
from math import prod
from flint import fmpz_mat
from v20jettwin_alphabet import (X,h,t,U,V,Y,Q,W,P,R,Z,Qp,G,RX,RH,RT,
                                  diffs,decompose,s,atoms)
from v20rfour import results
def load_matrices():
    A=json.loads((results/'v20jettwin_107_matrices.json').read_text('utf8'))
    def block(q):
        return fmpz_mat([[q[str(i)].get(str(j),0)for j in range(21)]for i in range(21)])
    assert len(A)==18
    return list(map(block,A))
def compatible(M,p,idx,patterns):
    # [A_i, restriction of the tangential part to x=r_i]=0.
    roots=M[:p];tails=M[p:];n=0
    for i,A in enumerate(roots):
        for col,B in enumerate(tails):
            C=B
            for j,D in enumerate(roots):
                if j==i:continue
                C=C+D*patterns[min(i,j),max(i,j)][1][col]
            assert A*C==C*A,(idx,i,col)
            n+=1
    return n
def universal_checks():
    from v20rayaudit import audit
    from v20connection import initial
    rows=json.loads((results/'v20rfglobal_masks.json').read_text('utf8'))['physical']
    labels=json.loads((results/'v20rftwin_support.json').read_text('utf8'))
    assert labels['labels']==['a','f','i','h','l','a+f','i+h','z','z+3-j','m0','m1','m2','m3','m2+m3']
    for e in labels['groups']:
        assert min(e['minimum'][8:])>=0 and e['maximum'][13]<=3
        assert all(a>=b for a,b in zip(e['minimum'],(0,-1,-1,-1,-2)))
    S=set();n=0
    for I,p,J,count in rows:
        if set(I)-{15}!={13,14}:continue
        n+=count
        assert set(J)<={13,14}
        S.update(a for j in range(len(p)+1)for a in combinations(p,j))
    assert n==labels['count']==49285
    fans=[]
    for p in sorted(S):
        D=initial((13,14,15),p,(13,14))
        ray=audit(D,{(0,)*len(D):1},[1,2,3,4,5]+[i+7 for i in p],False)
        flat={tuple(r) for r,z,m in ray if not z}
        d=len(p)+2
        expect={(0,0,0)+(-1,)*d}
        expect.update((0,0,0)+tuple(int(i==j)for j in range(d))for i in range(d))
        assert flat==expect
        fans.append(dict(p=p,rays=len(ray),zero_b_slopes=sorted(flat)))
    M=load_matrices()
    z=fmpz_mat(21,21)
    missing=[i for i,m in enumerate(M)if m==z]
    assert missing==[9,12,16,17]
    roots=[diffs(0),diffs(1)]
    q1=compatible(M,7,'X',roots[0]);q2=compatible(M[7:],6,'H',roots[1])
    a=[pair for pair,(_,e)in roots[0].items()if e[2]]
    b=[pair for pair,(_,e)in roots[0].items()if e[5]]
    c=[pair for pair,(_,e)in roots[1].items()if e[-1]]
    assert a==[(0,2)] and b==[(5,6)] and c==[(2,5)]
    assert set(a[0]+b[0]).isdisjoint((3,4))
    assert not any(e[-1]for _,e in roots[0].values())
    # (X,H,t) -> (X,Y,UV) -> (1/X,1/Y,q) in two triangular steps.
    jac=s.factor(s.diff(U*V,t)/(X**3*Y**3*(1-X)))
    gram=s.factor(2*Z*U*V)
    factors=[X,Y,1-X,1-Y,W,P,R,Z,Q,1-Q,Qp,1-Qp,G,U-V,
             1/X-1+Q,1/Y-1+Q,gram,jac]
    rational=[]
    for f in factors:
        k,v=decompose(f)
        assert all(v[i]==0 for i in (9,12,16,17)),(f,v)
        assert s.factor(f/(k*prod(a**j for a,j in zip(atoms,v))))==1
        rational.append(dict(f=str(s.factor(f)),k=k,v=v))
    # Leading t=1 alphabet, with X=V+(U-V)xi.
    xi=s.Symbol('xi')
    lead=[]
    for i,r in enumerate(RX):
        g=s.factor(((X-r)/(1-t)**int(i in (3,4))).subs(X,V+(U-V)*xi))
        g=s.factor(g.subs(t,1))
        for f in s.fraction(g):
            for p,e in s.factor_list(f)[1]:
                assert p in (h,h-1,h-2,xi,xi-1) or -p in (h,h-1,h-2,xi,xi-1),p
        lead.append(str(g))
    return dict(input_rows=n,fans=fans,ray_count=sum(e['rays']for e in fans),
        X=[str(a)for a in RX],H=[str(a)for a in RH],t=[str(a)for a in RT],
        raw_zero_matrices=missing,commutators=[q1,q2],denominators=rational,
        X_collisions=[a[0],b[0]],H_collisions=c,t1_leading_X=lead,
        t1_active_H=[str(r.subs(t,1))for j,r in enumerate(RH)if j not in (2,5)],
        final_factors=[str(k)for k in RT[:-1]],max_weight=5)
if __name__=='__main__':
    H=universal_checks()
    print(H['ray_count'],H['commutators'],H['t1_leading_X'],H['final_factors'])
    (results/'v20rfglobal_twin.json').write_text(json.dumps(H,indent=1)+'\n','utf8')
