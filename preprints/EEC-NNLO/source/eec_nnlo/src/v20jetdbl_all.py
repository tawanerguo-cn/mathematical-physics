"""Assemble all 12779 real rows for I=7,11,15^k. b=-epsilon; S0,S1 are
known exactly from the signed-ray calculation in v20jetdbl_terminal.py."""
from v20jetdbl import colors,results,read
from v20jetdbl_lower import dump
from collections import Counter
import json
import sympy as s
b=s.Symbol('b')
S0,S1=s.symbols('S0 S1')
def load(key):
    return json.loads((results/('v20jetdbl_'+key+'.json')).read_text(encoding='utf8'))
def series(row):
    return sum(s.sympify(x)*b**int(i)for i,x in row['b'].items())
def proj(poly):
    w=s.expand(poly)
    assert all(t.as_powers_dict().get(b,0)>=-3 for t in s.Add.make_args(w))
    return [w.coeff(b,i)for i in range(-3,2)]
def finish():
    from v20casecheck import require_color
    check=load('residue')
    sub=load('parallel_numeric')[-1]['b2S']
    for x,y in zip(sub,check['parallel']):
        assert abs(s.Float(x,32)-s.sympify(y).evalf(32))<1.e-11
    terminal=list(map(s.sympify,load('terminal')['real']))
    assert terminal[:2]==list(map(s.sympify,check['parallel']))
    assert all(abs(s.Float(x,32)-y.evalf(32))<1.e-7 for x,y in zip(sub,terminal))
    numeric={S0:terminal[2],S1:terminal[3]}
    cross=sum(map(series,load('cross_one')+load('cross_ind')+[load('cross_5'),load('cross_10')]))
    cross=proj(cross*sum(b**j for j in range(6)))
    print('cross',cross,flush=True)
    assert cross[0]==0 and cross[1:3]==list(map(s.sympify,check['cross']))
    crossed=sum(x*b**(i-3)for i,x in enumerate(cross))
    parallel=sum(s.sympify(x)*b**(i-2)for i,x in enumerate(check['parallel']))+S0+b*S1
    pinched=load('pinch_one')+load('pinch_dbl')+load('pinch_ind')
    signed=sum(series(load('signed_'+str(j)))for j in [0,1])
    counts=Counter(c for P in read().values()for c,*args in P)
    assert sum(counts.values())==12779
    vals={};nums={};extras={};old={};eps={}
    for c in [0,1,2,4]:
        col=colors[c]
        W=load(col)
        if not W['terms']:raise ValueError('No single-pole terms for '+col)
        for term in W['terms']:require_color(term.get('c'),col,'v20jetdbl_'+col)
        start=sum(s.sympify(x)*b**i for i,x in zip(W['powers'],W['values']))
        assert sum(t['records']for t in W['terms'])+W['omitted']==counts[c]
        other=sum(series(t)for t in pinched if t['color']==col)
        if c<3:
            f=[1,-s.Rational(3,2),s.Rational(1,2)][c]
            other+=f*(signed+parallel*(1+b)*(b**3-3*b**2+4*b+4))
            other+=[1,-2,1][c]*crossed*(1+b)**3
        y=proj(start+other)
        old[col]=list(map(str,y))
        y=[s.expand(x.subs(numeric))for x in y]
        assert not any(x.free_symbols for x in y)
        vals[col]=list(map(str,y))
        eps[col]=[str((-1 if (i-3)%2 else 1)*x) for i,x in enumerate(y)]
        nums[col]=[str(x.evalf(42))for x in y]
        extras[col]=[str(s.expand(x.subs(numeric)))for x in proj(other)]
        print(col,nums[col],flush=True)
    W=dict(scope='K3q;4, I=(7,11,15) and (7,11,15,15), all J and all colors, normalized, b=-epsilon.',
        records={colors[c]:v for c,v in counts.items()},powers=[-3,-2,-1,0,1],
        values=vals,numeric=nums,epsilon=eps,before_terminal=old,extra_double_poles=extras,cross_scalar=list(map(str,cross[1:])),
        parallel_scalar=dict(S0=str(terminal[2]),S1=str(terminal[3]),exact='v20jetdbl_terminal.py and derivations/v20jetdbl.md',
                             quadrature=sub,absolute_gaps=[str(abs(s.Float(x,32)-y.evalf(32)))for x,y in zip(sub,terminal)]))
    dump('all',W)
if __name__=='__main__':finish()
