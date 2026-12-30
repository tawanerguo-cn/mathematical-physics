"""Ordinary MZV certificate through weight five for crossed masses.

Run python src/v20w1314_local.py from eec_nnlo.  The proof does not use
the optional N=1 regression, which is evaluated at the very end.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(855)
from v20w1314_lift import *
from v20rfour import results

def local_checks():
    # Residue at t=1 in X,H, and at t=-1 in xi=X/U,kappa=1/U.
    L=json.loads((results/'v20jettwin_107_matrices.json').read_text('utf8'))
    LL=np.array([[[a[str(i)].get(str(j),0)for j in range(21)]for i in range(21)]for a in L])
    assert (LL[14]==np.diag([0]*18+[2]*3)).all()
    assert not sum(LL[j]for j in (15,7,9,10,11,12)).any()
    # Single-beam resultant check with q=1, r=0 and x=infinity
    # as tangents. A constant or a change of sign is immaterial.
    x,r,q=s.symbols('x r q')
    F=[x,1+x,q,1-q,r,1-r,q*x+r,x+r,1+q*x]
    reductions=[]
    for y in (r,q,x):
        assert all(s.degree(a,y)<=1 for a in F)
        A=[a for a in F if a.has(y)]
        U=[a for a in F if not a.has(y)]
        U.extend(s.diff(a,y)for a in A)
        U.extend(s.resultant(a,b,y)for a,b in itertools.combinations(A,2))
        F=set()
        for u in U:
            c,l=s.factor_list(u)
            assert c in (-1,1)
            F.update(a for a,k in l)
        reductions.append(sorted(map(str,F)))
    assert not F
    return reductions

def stored_n1(data):
    labels,den,(J,X,Z,N,A,T,B)=data
    overview=json.loads((results/'v20rftwin_1.json').read_text('utf8'))
    audit={}
    allowed={s.S.One,s.pi**2,s.pi**4,s.zeta(3),s.zeta(5),s.pi**2*s.zeta(3)}
    for mode,c in itertools.product(range(3),(0,1,2,3,4,6)):
        path=results/f'v20rftwin_1_{mode}_{c}.json'
        D=json.loads(path.read_text('utf8'))
        assert (D['N'],D['mode'],D['c'])==(1,mode,c)
        assert D['powers']==list(range((-4 if not mode else -5),1))
        for v in D['b']:
            assert all(e in allowed for e,q in expand(s.sympify(v)))
        key=f"{mode}_{overview['colors'][c]}"
        audit[key]=dict(rows=sum(D['counts'].values()),powers=len(D['b']))
        if mode!=2:continue
        assert D['endpoint_residual']==[]
        rows=json.loads((results/f'v20rftwin_1_2_{c}_rows.json').read_text('utf8'))['rows']
        # Includes the exact rational b polynomials, before the final
        # gamma factor. Compare every degree and constant separately.
        cnt=0
        for d in range(5):
            ids=[j for j,(k,m)in enumerate(labels)if d+k<=5]
            K=math.lcm(*(int(Q(q[d]).q)for i,j,a,q in rows if d<len(q)))
            V=np.zeros((3,882),dtype=object)
            for i,j,a,q in rows:
                if d>=len(q)or not Q(q[d]):continue
                if i<3:
                    assert j==0
                    V[i,a]+=int(Q(q[d])*K)
                else:
                    # In these examples any quadratic component is beyond
                    # the mixed weights (its direct word test is separate).
                    assert i==3 and j in (0,1) and d>=3
            assert not (V[1]@X[:,ids]).any() and not (V[2]@Z[:,ids]).any()
            assert not (V[0]@A[:,ids]+V[1]@T[:,ids]+V[2]@B[:,ids]).any()
            cnt+=len(ids)
        audit[key].update(terminal_rows=len(rows),folded_tests=cnt)
    assert sum(q['rows']for q in audit.values())==sum(q['count']for q in overview['audit'])
    return audit

def run():
    checks=local_checks()
    data=fold()
    labels,den,out=data
    report={'family':'RR I=(13,14,15^k), z^(N-1+3b) for every fixed integer N>=0',
            'through':'b^0','max_weight':5,'basis':['1','pi^2','zeta(3)','pi^4','pi^2*zeta(3)','zeta(5)'],
            'one_beam_successive_resultants':checks,
            'ordering':'At each weight, the j-th sparse lift multiplied by 1/(scale[j]*denominator[j]) gives the local lift of the folded column. Indices start at 0.',
            'labels':[dict(weight=n,monomial=str(e),denominator=d)for (n,e),d in zip(labels,den)],
            'certificate':lift(data)}
    report['separate_N1_regression']=stored_n1(data)
    dest=results/'v20w1314.json'
    dest.write_text(json.dumps(report,separators=(',',':'),ensure_ascii=False)+'\n',encoding='utf8')
    print(dest,'OK',flush=True)
    return report
if __name__=='__main__':run()

