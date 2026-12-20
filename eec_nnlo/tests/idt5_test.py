"""Smoke and exact-identity checks for identical-exchange RR only."""
from idt5_check import *
from idt5_scalar import terms,evaluate_laurent

def run():
    info=json.loads((ROOT/'results/idt5_check.json').read_text())
    assert info['archive']==ARCH and info['order']==NAMES
    a=integer_event(31)
    z=raw(a)
    assert z==evaluate(exact_inv(a))
    assert z==[Fraction(u) for u in info['exact'][0]['entries']]
    assert evaluate_laurent(exact_inv(a),terms('AB14352'))==z[3]
    p=event(np.random.default_rng(311803))
    h=spincheck(p)
    for k in ['pair','photon','gluon','Nc2','Nc3','Nc5']:
        assert h[k]<1e-9 and max(r[k] for r in info['spin'])<1.e-9
    avg=sum(sig(p[list(o)]) for o in ORIENT)/4
    assert np.allclose(rr(p),avg,rtol=1.e-10,atol=1.e-9)
    assert np.allclose(rr(p),rr(p[list(X)]),rtol=1.e-9,atol=1.e-8)
    for d in info['cdr']:
        s=list(map(Fraction,d['s']))
        u=np.array([[Fraction(x) for x in row] for row in d['falling_coeffs']],dtype=object)
        assert all(at(u,4,d['base'])==evaluate(s))
        if d['base']==4:assert (polynomial(np.array(d['p']))==u).all()
    a,b=info['cdr'][0]['falling_coeffs'],info['embedded']['base5_coeff']
    a,b=[np.array([[Fraction(x) for x in row] for row in r],dtype=object) for r in (a,b)]
    for k in info['embedded']['check_dims']:assert all(at(a,k,4)==at(b,k,5))
    print('identical 4qg exchange: exact trace, physical spin, SU(2,3,5), swaps, scalar kernel, CDR base checks OK')
if __name__=='__main__':run()
