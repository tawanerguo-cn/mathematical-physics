"""Coefficient checks using alternative analytic reductions and the original angular transform."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from v20rhardall_solve import *
from v20rthree_gamma import Gamma
from math import factorial,prod
@lru_cache(None)
def scale(level):
    # Independent shift to p=-1, with a polynomial rather than a factored
    # symbolic series. The known leading-angle table gives a second check.
    b=Series([0,1],prec=level+1)
    r=(1+2*b)**2*(2+2*b)/(2*(1+b)*prod(j+6*b for j in range(1,5)))
    Z=[sy.S.One]
    for n in range(1,level+1):
        Z.append(sy.expand(sum((Z[n-j]*(-1)**j*(2*2**j-1-6**j)*sy.zeta(j)for j in range(2,n+1)),sy.S.Zero)/n))
    return [sy.expand(sum(sy.Rational(str(r[j]))*Z[n-j]for j in range(n+1)))for n in range(level+1)]
def read(file):return json.loads((results/file).read_text(encoding='utf8'))
def exact(q,w):
    for i in set(q)|set(w):
        assert not sy.expand(sy.sympify(q.get(i,0))-sy.sympify(w.get(i,0))),(i,q,w)
def direct(p,n,level):
    # Expand in r=z/(1-z), before the Pfaff transformation, using the
    # known prefactor of the x^(-1) layer and rational Beta shifts.
    ctx.cap=max(ctx.cap,level+1);b=Series([0,1],prec=level+1)
    one=Series([1],prec=level+1);J=3+4*b;eta=3+2*b
    h=one
    if p==-2:h=(eta+J-2)/(eta-2)
    else:
        for i in range(-1,p):h*=(eta+i)/(eta+J+i)
    total=0
    for j in range(n-p+1):
        m=n-p-j
        t=h*prod((-(J+i)*(eta+p+i)/(eta+J+p+i)for i in range(j)),start=one)
        total+=t*prod((eta+p+j-b+i for i in range(m)),start=one)/(factorial(j)*factorial(m))
    G=scale(level)
    return [sy.expand(sum(sy.Rational(str(total[j]))*G[t-j]for j in range(t+1)))for t in range(level+1)]
def angular():
    tests=[(n,p)for n in range(-2,7)for p in range(-2,n+1)]+[(17,p)for p in (-1,0,4,9)]
    for n,p in tests:
        for v,w in zip(transform(n,p,6),direct(p,n,6),strict=True):assert not sy.expand(v-w),(n,p,v,w)
    x=read('v20rthree_match.json')
    for c,tab in x['q_m1'].items():
        exact(physical(-1,{-2:x['q_m2'].get(c,{}),-1:tab}),x['RR_A1'].get(c,{}))
    return dict(orders=tests,series_checks=7*len(tests),all_leading_colors=sorted(x['q_m1']))
def main():
    st=time.monotonic()
    checks=angular()
    print('angular',checks['series_checks'],flush=True)
    samples=read('v20rthree_m1.json')['entries']
    target=results/'v20rhardall_check.json'
    out=dict(certificate_sha256=digest(boundfile),angular=checks,examples=[],complete=False)
    cases={3:(0,1),23:(0,-1),29:(0,2),132:(6,-1),612:(6,0),626:(2,2)}
    for i,e,rows in E.data(cases):
        c,p=cases[i];r=single(i,e,rows,c,p)
        if i in (3,29):
            alt=Gamma(i,e,rows,c).solve(p+e.count(3))
            r['comparison']='explicit Euler Gamma products'
        elif i==612:
            alt=read('v20rhard_batch_612.json')
            assert len(alt['members'])==1 and alt['members'][0]['i']==612
            r['comparison']='two complete inverse Laplace clusters and a triangular change of masses'
            alt={'b':alt['b'][str(c)]}
        elif i==626:
            alt=read('v20rhard_n2.json')['rows'][0]
            assert alt['gauge']!=r['branches'][0].get('gauge',book()['groups'][i]['branches'][0]['gauge'])
            r['comparison']='alternate spectator gauge'
        else:
            row=next(t for t in samples if t['i']==i)
            alt=next(t for t in row['values']if t['c']==c)
            assert alt['x_power']==p
            r['comparison']='original Mellin table, full single mass chart' if i==132 else 'original Mellin table'
        exact(r['b'],alt['b'])
        if i in (3,29):
            z=at_z(i,c,p)
            v=Gamma(i,e,rows,c)
            ref=physical(p,{q:v.solve(q+e.count(3))['b'] for q in range(-e.count(3),p+1)})
            exact(z['b'],ref)
            r['physical_b']=ref
        print(i,c,p,'exact',r['b'],round(time.monotonic()-st,2),flush=True)
        r['exact']=True
        out['examples'].append(r);write(target,out)
        clear()
    out['complete']=True
    write(target,out)
if __name__=='__main__':main()
