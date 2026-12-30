"""Finite matrix checks for the RV01 restriction to ordinary zeta values.
See derivations/v20r01.md for the two residue arguments valid for all n."""
from v20rfguard import guard
if __name__=='__main__':guard(530)
from v20r01_poles import masters,pref,source,s
from v20r01_de import F,PDE
from v20r01_front import selected,denominators
from v20input import results
import json,sys
from collections import defaultdict

def matrices():
    # Horizontal system in x,P, using x = P f.
    Q=s.zeros(5)
    H=PDE[0][:5,:5]+F[2]+F[3]
    K=PDE[1][:5,:5]-F[3]
    assert not F[3].todok()
    assert F[2]==s.diag(0,0,0,0,2)
    assert PDE[0][:,19]==s.zeros(20,1)
    for A in PDE:assert A[:15,15:]==s.zeros(15,5)
    # Restriction to the movable section x=P-1.
    assert PDE[0][15:,15:]==H-sum(F,Q)
    assert PDE[1][15:,15:]==K+F[0]
    assert PDE[2][15:,15:]==F[2]
    assert all(not A[i,4]for A in F for i in range(4))
    # Flatness of dY=b Omega Y in x,P; Omega is dlog, dOmega=0.
    x,P=s.symbols('x P')
    U=F[0]/x+F[1]/(x-P)+F[2]/(x-1)
    V=(H-sum(F,Q))/P+K/(P-1)-F[1]/(x-P)
    assert (U*V-V*U).applyfunc(s.cancel)==Q
    for A in F:assert all(not A[i,j]for i in(0,1,4)for j in(2,3))

def families():
    mixed=[];count=0
    for g,i,E,N,I,lo in selected():
        ds,no,swap=denominators(E,N,I)
        assert E.count(13)+E.count(14)<=1
        count+=1
        if len(I)!=3:continue
        if not E.count(14 if swap else 13)or not any(k[10]for k,*_ in ds):continue
        assert all(k[5]==k[9]and not k[8]for k,*_ in ds)
        assert not E.count(7)and not E.count(11)
        mixed.append(g)
    assert count==240
    return mixed

def check(nmax):
    matrices()
    mixed=families()
    n=5
    M=masters(n);r,B=pref(n)
    a=r.series(n-3)
    V=[s.expand(sum(a.get(j-3,0)*B[i-j]for j in range(i+1)))for i in range(n+1)]
    assert V[0]==1
    allowed=(s.S.One,s.pi**2,s.zeta(3),s.pi**4,s.pi**2*s.zeta(3),s.zeta(5))
    all_f=s.Matrix.hstack(*F)
    rows=defaultdict(lambda: [s.S.Zero]*len(allowed))
    extra=[]
    for h in range(n+1):
        w=[[s.expand(sum(V[k]*M[j][h-k][i]for k in range(1+h)))for i in range(20)]for j in range(3)]
        # x-exact rows integrate to zero at every P.
        assert (all_f*s.Matrix(w[2])).applyfunc(s.expand)==s.zeros(5,1)
        for j in range(3):
            for i in range(20):
                u=w[j][i]
                if j==2 and i not in (14,19):continue
                if (j,i)==(0,19):continue
                for t in s.Add.make_args(u):
                    c,v=t.as_coeff_Mul()
                    assert v in allowed,(h,j,i,t)
                    if c:rows[h,j,i][allowed.index(v)]+=c
        for j in (0,1):
            for i in range(20):
                if any(t.as_coeff_Mul()[1]not in allowed for t in s.Add.make_args(w[j][i])):
                    extra.append((h,j,i))
    assert extra==[(3,0,19),(4,0,19),(5,0,19)]
    count=0
    for n in range(nmax+1):
        A=defaultdict(lambda:s.S.Zero)
        for (c,k,j,i),z in source(n):
            assert z.val()>=-2 and (j,i)!=(0,19)
            if j==2:assert i in(14,19)
            for d,v in z.series(3).items():
                for h in range(3-d+1):
                    row=rows.get((h,j,i))
                    if row:
                        A[c,k,h+d-3]+=v*sum(a*q for a,q in zip(allowed,row))
        from v20input import colors
        tab={(colors[c],k,p):s.expand(a)for (c,k,p),a in A.items()if s.expand(a)}
        f=results/('v20r01_sum.json' if n==0 else f'v20r01_next{n}.json')
        ref={(c,k,p):s.sympify(v)for c,k,d,p,v in json.loads(f.read_text(encoding='utf8'))['terms']}
        assert tab==ref
        count+=len(tab)
    out=dict(scope='RV01 rational projection through finite order. Modulo x exact forms, the P=2 row may use columns 14 and 19. Column 19 at P=0 is absent.',
             lanes=240,Y_and_W=mixed,orders_checked=list(range(-1,nmax+1)),replayed=count,
             basis=list(map(str,allowed)),exception=extra,
             weights=[[h,j,i,*map(str,v)]for (h,j,i),v in sorted(rows.items())if any(v)])
    (results/'v20r01_periods.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
    print('orders',out['orders_checked'],'replay',count,'rows',len(out['weights']))
if __name__=='__main__':check(int(sys.argv[1])if len(sys.argv)>1 else 1)
