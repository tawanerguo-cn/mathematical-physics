"""Regression and independent fixed-angle checks. Run with --report for the long test."""
import json,sys
from pathlib import Path
from mpmath import mp
import abss,abss_series as aps
import ab_secondary as sec
from nlo_ss import components as ss
from lo import stripped
ROOT=Path(__file__).resolve().parents[1]
def check(report=False):
    mp.dps=42
    rows=[]
    grid=(ROOT/'data/nine_z.txt').read_text().split() if report else ['.5']
    N=344 if report else 68
    a=aps.coeff(N)
    for x in grid:
        z=mp.mpf(x)
        old=ss(z)[0]
        tree=aps.miller(z,N,'tree')
        exact=aps.evaluate(z,a)
        val=aps.miller(z,N)
        low=aps.miller(z,max(N//2,24))
        q,b=abss.fold(float(z),36 if report else 16)
        err=abs(q-val)/max(1,abs(val))
        eq=abs(exact-val)
        assert err< (mp.mpf('3e-11') if report else mp.mpf('1e-6')) and eq<mp.mpf('1e-26')
        assert abs(tree-old)<mp.mpf('1e-26') and abs(b-old)<mp.mpf('1e-11')
        rows.append(dict(z=x,series=mp.nstr(val,32),degree=N,quad=q,quad_abs=float(abs(q-val)),quad_scaled=float(err),
           Miller_vs_q=float(eq),half_Miller_delta=float(abs(low-val)),tree_quad_abs=float(abs(b-old)),tree_series_abs=float(abs(tree-old))))
    z=mp.mpf('.5')
    pr=sec.components(z,20)
    rgl=sec.components(z,20,L=1)
    assert abs(pr['subtotal']-rgl['subtotal']-stripped(z))<mp.mpf('1e-36')
    assert abs(pr['subtotal']+mp.mpf('17.22143384137186727415909582'))<mp.mpf('1e-25')
    import eec
    try:eec.C(z)
    except NotImplementedError:pass
    else:raise AssertionError('missing-channel guard')
    print('fold max scaled difference',max(x['quad_scaled'] for x in rows),'Miller vs q',max(x['Miller_vs_q'] for x in rows))
    if report:
        out={'points':rows,'RG_residual':str(pr['subtotal']-rgl['subtotal']-stripped(z))}
        small=sec.distribution()['small']
        c=[mp.mpf(str(y.evalf(42))) for y in small]
        out['smallLP']=[]
        for x in ['1e-5','1e-9','1e-15','1e-25']:
            z=mp.mpf(x)
            val=sec.components(z,34)['subtotal']
            d=z*val-mp.polyval(c[::-1],mp.log(z))
            out['smallLP'].append(dict(z=x,delta=str(d)))
        assert abs(d)<mp.mpf('1e-20')
        r=aps.value('0.9999',digits=23)
        direct,b=abss.fold(.9999,52)
        out['back_test']={'z':'0.9999','miller':str(r),'direct':direct,'abs':float(abs(r-direct))}
        assert abs(r-direct)<mp.mpf('1e-8')
        (ROOT/'results/abss.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':check('--report' in sys.argv)
