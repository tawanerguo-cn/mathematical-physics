"""Finite support and algebra checks for the balanced multisum construction."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
res=Path(__file__).resolve().parents[1]/'results'

def parallel():
    """All N use the same factors of the signed parallel scalar."""
    x,y,q,r,p,w=sp.symbols('X Y q R p w')
    k=1+x*(1+y);u=x*(1+y)*(1+r)+r
    f=(1+x)*u+p*k*r
    t0=(1+x)*q*(1+y)+y
    t1=(1+x+q)*q*(1+y)
    t=t1+(r+w*(1+r))*t0
    raw=[x,1+y,q,1+r,p,1+p,w,1+w,k,u,f,t,q*(1+y)+y,1+q,q**2*(1+y)-y]
    extra=[x,1+y,q,1+r,p,1+p,1+w,t]
    assert set(extra)<=set(raw)
    def factors(expressions):
        ans=set()
        for e in map(sp.expand,expressions):
            if not e.free_symbols:continue
            for g,_ in sp.factor_list(e)[1]:
                g=sp.expand(g)
                ans.add(g if sp.Poly(g).LC()>0 else -g)
        return ans
    data=factors(raw)
    steps=[]
    for a in (p,w,r,x,y):
        active=[d for d in data if d.has(a)]
        assert all(sp.degree(d,a)==1 for d in active)
        cols=[(d.coeff(a),d.subs(a,0))for d in active]
        new=[d for d in data if not d.has(a)]
        new.extend(c for v in cols for c in v)
        new.extend(A*D-B*C for (A,B),(C,D) in combinations(cols,2))
        row=dict(axis=str(a),total=len(data),active=sorted(map(str,active)))
        steps.append(row)
        data=factors(new)
    assert data=={q,q-1,q+1,2*q+1,q**2+1,q**2-q-1,q**2+q+1},data
    return dict(steps=steps,last=sorted(map(str,data)))

def residues():
    """Check the full path-intersection DAG for the nonordinary RV classes."""
    from v20rmvglobal_short import names,chart,step,cache
    records=json.loads((res/'v20rmvglobal_short.json').read_text(encoding='utf8'))
    stats=[]
    for i,row in enumerate(records):
        p=row['plan']
        if p['method']!='fubini':continue
        F=chart(tuple(row['B']),tuple(row['N']),p['fix'],p['style'])
        D={0:set(F)}
        removed=0;stages=0;nonlinear=0
        for mask,axes in sorted((int(k),v)for k,v in p['masks'].items()):
            candidates=[]
            for a in axes:
                source=tuple(sorted(D[mask^(1<<a)]))
                assert all(cache[k].degrees()[a]<=1 for k in source)
                candidates.append(set(step(source,a,56)))
            final=D[mask]=set.intersection(*candidates)
            omit=set.union(*candidates)-final
            removed+=len(omit)
            nonlinear+=sum(max(cache[k].degrees())>1 for k in omit)
            stages+=int(len(axes)>1)
        assert not D[p['S']]
        u=0
        for letter in p['path']:
            a=names.index(letter)
            assert all(cache[k].degrees()[a]<=1 for k in D[u])
            u|=1<<a
        assert u==p['S']
        stats.append(dict(index=i,degree=len(row['B']),masks=len(D)-1,intersections=stages,
                          omitted=removed,nonlinear_omitted=nonlinear))
    assert len(stats)==18
    return stats

def joint_faces():
    """No extra W contact after descent with both 7 and 11 still present."""
    from v20rayaudit import audit
    from v20connection import initial
    rows=json.loads((res/'v20rfglobal_masks.json').read_text(encoding='utf8'))['physical']
    supports=set()
    for I,p,J,count in rows:
        if set(I)-{15}=={7,11}:
            assert set(J)<={7,11}
            supports.update(a for j in range(len(p)+1)for a in combinations(p,j))
    assert len(supports)==6
    checks=[]
    for p in sorted(supports):
        D=initial((7,11,15),p,(7,11))
        rays=audit(D,{(0,)*len(D):1},[1,2,3,4,5]+[i+7 for i in p],False)
        flat={tuple(r)for r,z,m in rays if not z}
        d=len(p)+2
        expect={(0,0,0)+(-1,)*d}
        expect.update((0,0,0)+tuple(int(i==j) for j in range(d))for i in range(d))
        assert flat==expect
        checks.append(dict(edges=p,rays=len(rays),zero=sorted(flat)))
    return checks

def endpoint():
    """Recover simultaneous moving exponents and logarithmic multiplicity."""
    t=sp.Symbol('tau')
    cases=[]
    for roots in ((-2,1,4),(0,1,2,4),(-3,0,2)):
        for r in (0,1,2):
            pairs=[(s,h) for s in roots for h in range(r+1)]
            m=len(pairs)
            A=sp.Matrix(m,m,lambda l,i:
                sp.Integer(pairs[i][0])**(l-pairs[i][1])/sp.factorial(l-pairs[i][1])
                if l>=pairs[i][1] else 0)
            assert A.det()!=0
            coeff=sp.Matrix([t**(i%4-1)*(i+1)for i in range(m)])
            logs=sp.Matrix([sum(coeff[i]*(t*s)**(l-h)/sp.factorial(l-h)
                            for i,(s,h) in enumerate(pairs)if h<=l)for l in range(m)])
            v=A.inv()*sp.Matrix([logs[l]/t**l for l in range(m)])
            assert all(sp.expand(v[i]*t**h-coeff[i])==0 for i,(s,h)in enumerate(pairs))
            cases.append([roots,r,m,str(A.det())])
    return cases

def check_angles():
    """The Cauchy angular Gauss function can be used without index stepping."""
    b=sp.Symbol('b')
    cases=[]
    for k in range(1,13):
        a=sp.rf(1-b,k)/sp.rf(1+b,k)
        prev=sp.rf(1-b,k-1)/sp.rf(1+b,k-1)
        assert sp.cancel((k+b)*a-(k-b)*prev)==0
        # Direct azimuthal average of the 2k-th coefficient of
        # (1-2 sqrt(v) cos(theta)+v)^(-1), on a common denominator.
        direct=sum((-1)**(k-l)*4**l*sp.binomial(k+l,2*l)*
                   sp.rf(sp.Rational(1,2),l)*sp.rf(1+b+l,k-l)for l in range(k+1))
        assert sp.expand(direct-sp.rf(1-b,k))==0
        cases.append(k)
    # Signed changes of factorial orders. Constant integer shifts are ignored.
    j,l,q,h,d,m,a,c=sp.symbols('j l q h d m a c')
    eqs={
        'P3':(j+2*a+q)+(l+2*c+q)-j-l-a-c-q-(a+c+q),
        'RR2 radial Laplace':(a+c+m)-a-c-m,
        'RR4 source':d+(-d),
        'sphere tensor':(2*a+q)+(2*c+q)-a-c-q-(a+c+q),
        'RV01 outer':-(l+q)-q+(l+2*q),
        'RV10 loop Laplace':2*h-h-(a+c)+(a+c-h),
        'azimuth':m-a-(m-2*a)-a,
    }
    assert all(sp.expand(t)==0 for t in eqs.values())
    return cases

def run():
    rec=parallel()
    pts=endpoint();aa=check_angles()
    stats=residues();faces=joint_faces()
    out=dict(scope='Fixed symbolic supports, no numerical integration or recurrence guessing.',
             parallel=rec,intersections=stats,endpoint=pts,cauchy_indices=aa,faces_7_11=faces)
    (res/'v20rholonomic.json').write_text(json.dumps(out,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
    print('parallel',rec['last'],'intersections',len(stats),sum(x['intersections']for x in stats),
          'omitted',sum(x['omitted']for x in stats),'nonlinear',sum(x['nonlinear_omitted']for x in stats),
          'endpoint',len(pts),'angular',len(aa),'joint fan',sum(x['rays']for x in faces))
if __name__=='__main__':run()
