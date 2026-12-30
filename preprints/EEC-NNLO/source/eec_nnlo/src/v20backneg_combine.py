"""E3,E2 and the free-axis linear term. n=0, m=1 RV, chi=-1."""
from v20backneg_join import *
if __name__=='__main__':install(865)
def collect():
    a=['_betadeep1','_boxdeep1','5_der1']
    b=['_betadeep2','_boxdeep2','5_der2']
    c=['_betadeep3']
    assert read(a[-1])['deep'] and read(b[-1])['deep']
    A=sum_rows(c,0)
    pairs=[sum_rows(i,0)for i in (a,b)]
    derivatives=[sum_rows(i,-1)for i in (a,b)]
    for j,r in enumerate((a,b)):
        y=add(sum_rows(r,1),A,j-2)
        assert not y,(j,y)
    rows=pack(add(*pairs),2)+pack(A,3)
    sq={(i,j,k):sy.sympify(v)for i,j,k,v in rows}
    old={(i,j,k):sy.sympify(v)for i,j,k,v in read('')['rows']}
    assert {k:v for k,v in sq.items()if k[2]<0}==old
    independent=results/'v20backm1rv_high.json'
    hi={(i,-j,p):sy.sympify(v)for i,p,j,v in json.loads(independent.read_text(encoding='utf8'))['neg']if j in (-2,-3)}
    calc={k:v for k,v in sq.items()if k[2]<=k[1]-5}
    assert not {k:sy.expand(calc.get(k,0)-hi.get(k,0))for k in set(calc)|set(hi)
                if sy.expand(calc.get(k,0)-hi.get(k,0))}
    def fmt(y):return [[i,p,str(v)]for (i,p),v in sorted(y.items())]
    t=dict(scope=read('')['scope'],colors=colors,b_powers=list(range(-5,1)),q='chi+1',
           sources={source(k).name:sha256(source(k).read_bytes()).hexdigest()for k in a+b+c},
           format=read('')['format'],rows=rows,
           derivative_format=('Rows [color index, b exponent, value] give D, the coefficient of q^1 '
                              'on the free axis, summed over double residues. For three single-face '
                              'finite parts with the other two q equal, subtract D once from their sum.'),
           derivative=fmt(add(*derivatives)),Xt_and_images=pack(pairs[0],2),XY=pack(pairs[1],2),
           derivative_Xt_and_images=fmt(derivatives[0]),derivative_XY=fmt(derivatives[1]),
           checks=dict(Xt_simple_minus_twice_E3=0,XY_simple_minus_E3=0,
                       independent_high_rows=len(hi),matched_old_rows=len(old)))
    source('_full').write_text(json.dumps(t,indent=1)+'\n',encoding='utf8')
    print(len(rows),len(t['derivative']),t['checks'],flush=True)
    for row in t['derivative']:print(*row)
if __name__=='__main__':collect()

