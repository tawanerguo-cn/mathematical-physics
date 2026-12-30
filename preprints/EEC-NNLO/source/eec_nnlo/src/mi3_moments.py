"""Weighted leading-pole moments by analytic regularization and Gauss-series integration."""
from mi3_residues import *
def moment(r):
    f=s.cancel(r*z**5*(1-z))
    P=s.Poly(f.subs(L,0),z)
    Q=s.Poly(f.coeff(L),z)
    assert P.degree()<=3 and Q.degree()<=3
    assert P.nth(3)==sum(Q.nth(3-m)/m for m in range(1,4))
    v=-Q.nth(3)*s.pi**2/6
    for m in range(1,4):
        v+=(-P.nth(3-m)+Q.nth(3-m)*(s.harmonic(m-1)-s.Rational(1,m)))/m
    return s.simplify(v)
def alternate(table,n):
    # Integrate z first by the convergent Taylor expansion of I_x.
    val=0
    for (r,c,i,j,g),p,q in table:
        k=next(l for l,t in enumerate(q) if t)
        if k!=n:continue
        assert not g
        A=3+i;B=5+j
        val+=mp.beta(A,B)*p[0]/(768*q[k])*mp.beta(r+2,c+2)*mp.hyper([A,A,r+2],[A+B,r+c+4],1)
    return val
if __name__=='__main__':
    mp.mp.dps=40
    out={}
    for source,prefix in [(tab(),'PG_'),(json.loads((ROOT/'results/mi3_extra.json').read_text()),'')]:
        for k,v in source['groups'].items():
            n,r=residue(v)
            m=moment(r)
            alt=alternate(v,n)
            err=abs(mp.mpf(str(m.evalf(45)))-alt)
            print(prefix+k,n,m,mp.nstr(alt,12),mp.nstr(err,5),flush=True)
            assert err<mp.mpf('1e-35')
            out[prefix+k]=dict(power=-n,expression=str(m),alt=mp.nstr(alt,39),max_abs_error=mp.nstr(err,8))
    (ROOT/'results/mi3_moments.json').write_text(json.dumps(dict(weight='z(1-z)',groups=out),indent=1)+'\n')
