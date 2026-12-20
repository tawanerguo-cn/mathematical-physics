"""Check the GPL answer against the previously derived leading powers. No LP inputs in solve."""
from ex3_solve import *
import sys
import nlo
import mpmath as mp

def check(side,first=False):
    assert side in ('small','back')
    precision.dps=165 if side=='small' and not first else 95
    mp.mp.dps=90
    ep=json.loads((ROOT/f'results/exch_{side}.json').read_text())['decimal']
    b,c=[mp.mpf(ep[k]) for k in ('b','c')]
    z,n,r=('0.0001',104,.32) if side=='small' else ('0.9999',72,.34)
    if first:
        assert side=='small'
        n,r=95,.31
    refarg='0.01' if side=='small' else '0.99'
    baseline=json.loads((ROOT/'results/ex3_cert.json').read_text())['points'][refarg][0]
    def residual(x,C):return x*C-4*b*mp.log(x)/3-c
    d0=residual(mp.mpf('0.01'),mp.mpf(baseline['C']['real_center']))
    B,T,X=solve(z,n,r)
    assert X.imag.contains(0) and X.is_finite()
    assert B.real.contains(arb(mp.nstr(nlo.identical(mp.mpf(z)),80)))
    def mid(x):return x.mid().str(80,radius=False)
    d=residual(mp.mpf('0.0001'),mp.mpf(mid(X.real)))
    row=dict(z=z,nmax=n,ratio=r,dps=precision.dps,side=side,LP_inputs=ep,
             C=mid(X.real),radius=mid(2*X.rad()),C_imag=mid(X.imag),
             residual_at_distance_0p01=mp.nstr(d0,25),
             residual_at_distance_0p0001=mp.nstr(d,25))
    print(row,flush=True)
    suffix='_dps95' if first else ''
    (ROOT/f'results/ex3_{side}{suffix}.json').write_text(json.dumps(row,indent=2)+'\n')
    assert abs(d)<abs(d0)
if __name__=='__main__':check(sys.argv[1],'--first' in sys.argv)
