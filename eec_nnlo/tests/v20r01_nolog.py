"""Finite checks for the all-n removal of log 2 in the b^-2 coefficient.
See derivations/v20r01.md for the residue argument independent of n."""
from v20r01_front import denominators,selected
from v20r01_de import F,PDE,s
from v20r01_poles import weights,source
from v20input import results
import json,sys

def check(nmax=0):
    mixed=[];support=0
    for g,i,E,N,I,lo in selected():
        ds,no,swap=denominators(E,N,I)
        extras=E.count(13)+E.count(14)
        assert extras<=1
        support+=1
        if len(I)!=3:continue
        Y=E.count(14 if swap else 13)
        if not Y or not any(k[10]for k,*_ in ds):continue
        mixed.append(g)
        # All explicit P factors in these denominators accompany V.
        assert all(k[5]==k[9]and not k[8]for k,*_ in ds)
        assert E.count(7)==E.count(11)==0
    assert support==240
    assert not F[3].todok()
    for A in F:
        for i in (0,1,4):assert not A[i,2]and not A[i,3]
        for i in (0,1,2,3):assert not A[i,4]
    for A in PDE:
        for i in range(20):
            if i%5 in (0,1,4):
                assert not any(A[i,j]for j in range(20)if j%5 in (2,3))
    W=weights();danger=[];const=s.Matrix.hstack(*F)
    for h in range(4):
        for a in (1,2,4,5):
            for j in (0,1):
                for i in range(20):
                    if W[h][j][i][a]:danger.append((h,j,i,a))
            q=s.Matrix([W[h][2][i][a]for i in range(20)])
            # A constant x-primitive and the two coalescing kernels.
            assert const*q==s.zeros(5,1)
            for k in (0,1,4):
                assert q[10+k]==q[15+k]
    assert {(h,j,i)for h,j,i,a in danger}=={(3,0,19)}
    for n in range(nmax+1):
        for (c,k,j,i),z in source(n):
            assert z.val()>=-2
            if (j,i)==(0,19):assert z.val()>-2
    out=dict(lanes=support,Y_and_W=mixed,exception=danger,
             collision_log_tests=4*4*(5+3),orders_checked=list(range(-1,nmax+1)))
    print(out)
    (results/'v20r01_nolog.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':check(int(sys.argv[1])if len(sys.argv)>1 else 0)
