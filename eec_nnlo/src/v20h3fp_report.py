"""Simplify angular FP moments and infer exact constraints on H4+H5."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20h3fp import *
from flint import arb,ctx
from v20closed import coefficient


def singlet():
    a,b=hc.read('amplitude_qqg_contact'),hc.read('moments_ggg')
    inclusive=s.sympify(a['inclusive']['expression'])+s.sympify(b['inclusive']['exact'])
    self=s.sympify(a['self']['expression'])+s.sympify(b['self_contact']['exact'])
    return {key:dict(expression=str(s.expand(expr)),decimal=str(expr.evalf(64)))
            for key,expr in [('M0',inclusive/2-self),('M1',inclusive/2)]}


def alternating(words):
    """Change G(0,1,2;1) to the alternating Euler alphabet by path reversal."""
    from moments_euler import generate
    known={(-1,):s.log(2)}
    for n in range(2,max(map(lambda x:len(str(x)),words),default=1)):
        generate(n,known)
    Q={}
    for w in words:
        t=tuple(int(j)for j in str(w)[1:])
        assert set(t)<={0,1,2} and t[0]!=1 and t[-1]
        Q[w]=(-1)**len(t)*known[tuple(1-h for h in t[::-1])]
    return Q


def load():
    rows={}
    for c in COLORS[:-1]:
        path=checkpoint(c)
        if not path.exists():one(c)
        rows[c]=json.loads(path.read_text(encoding='utf8'))
    rows['S']=singlet()
    return rows


def value(expr):
    return m.numerical(expr,dps=72) if expr.free_symbols else expr.evalf(64)


def release():
    data=load()
    raw=hc.read('v20hard_moments')
    assert raw['gpl_sha256']==sha256(hc.hard.TABLE.read_bytes()).hexdigest()
    expr={name:{c:s.sympify(data[c][name]['expression']) for c in COLORS}for name in ['M0','M1']}
    symbols=set().union(*(x.free_symbols for tab in expr.values()for x in tab.values()))
    sub=alternating(symbols)
    out=dict(columns=COLORS,conventions=raw['conventions'].split(', C 6z')[0]+'. Catani and both three-parton singlets included.',
       required='Independent H4+H5 constraints in the same FP scheme. Derived as total/2 - v_i - H3_Mi at mu=Q.',
       notation='Gabc denotes G(a,b,c;1), M = -1 in a word. All GPLs use dt/(t-a).',
       expression={},decimal={},required_H45={},required_H45_decimal={},abs_gap_to_arb_midpoint={},
       checks={},unreduced=data,sha256={name:sha256((RESULTS/name).read_bytes()).hexdigest()
          for name in ['v20hard_moments.json','v20closed.json','v20virt.json','amplitude_qqg_contact.json','moments_ggg.json']})
    rest=set()
    for side,(key,table)in enumerate(expr.items()):
        for tag in ['expression','decimal','required_H45','required_H45_decimal','abs_gap_to_arb_midpoint']:
            out[tag][key]={}
        for i,(c,x) in enumerate(table.items()):
            X=s.expand(x.xreplace(sub))
            rest.update(X.free_symbols)
            if c=='Fff':
                target=(s.Rational(680,81)-8*s.pi**2/27)*[s.Rational(23,48),s.Rational(11,4)+s.pi**2/6][side]
                assert s.expand(X-target)==0
            num=value(X)
            assert abs(num-s.Rational(data[c][key]['decimal']))<s.Rational(1,10**55)
            b=raw['moments'][key]
            gap=abs(s.Rational(b['midpoints'][i])-num)
            with ctx.workdps(80):
                assert arb(b['vector'][i]).contains(arb(str(num)))
            H45=s.expand(coefficient(c,'total')/2-coefficient(c,'v'+str(side))-X)
            assert not (H45.has(s.Float)or X.has(s.Float))
            for tag,y in [('expression',X),('decimal',num),('required_H45',H45),
                          ('required_H45_decimal',value(H45)),('abs_gap_to_arb_midpoint',gap.evalf(8))]:
                out[tag][key][c]=str(y)
            print(key,c,X,'gap',gap.evalf(5),flush=True)
    out['checks']=dict(inside_all_14_arb_balls=True,tree_identity=True,original_gpl_count=len(sub),
                       remaining_gpl_symbols=sorted(map(str,rest)))
    save(RESULTS/'v20h3fp.json',out)
    return out


if __name__=='__main__':release()
