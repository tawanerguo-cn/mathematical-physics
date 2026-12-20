"""Symbolic pole and Fff checks, direct angular integration, legacy Catani and singlet checks."""
import argparse
from functools import lru_cache
import json
from math import factorial
from time import perf_counter
from flint import arb,ctx
import mpmath as mp
import sympy as sp
import ibp_vv
import ibp_three
import v20hard as hard
import v20hard_build as build

def read(name):
    return json.loads((hard.ROOT/'results'/(name+'.json')).read_text(encoding='utf-8'))

@lru_cache(1)
def setup():
    vals = build.entries()['sum_no_catani'][-1]
    # Independently extract the Fff Catani factor from the 20 and 11 records.
    A,B,H,z2,z3,z4,hf,ha,*_ = build.SYMBOLS
    norm = {(1,-1,0,0,0,0):1,(-1,1,0,0,0,0):1,(-1,-1,1,0,0,0):2}
    f = {e:0 for e in norm}
    for channel in ('F20','F11'):
        for e,(h,g),q,k,l in build.reduce.qqg.terms_for(channel):
            assert not any(h+g) and not l
            f[e] -= sp.Rational(q.numerator,q.denominator)*sp.pi**(2*k)*A**len(g)*B**len(h)/(factorial(len(h))*factorial(len(g)))
    for e,n in norm.items():
        c = f[e]/n
        assert sp.expand(c-c.xreplace({A:B,B:A}))==0
        net = vals[-1].as_expr().subs(z2,sp.pi**2/6)+2*c
        assert sp.expand(net)==sp.Rational(680,81)-8*sp.pi**2/27
    return sp.lambdify((A,B,H,z2,z3,z4,hf,ha),[x.as_expr() for x in vals],'mpmath',cse=True)

def direct(z,invstep):
    """Integrate both measurement channels on the full segment with antenna_h0."""
    fn = setup()
    z = mp.mpf(z)
    out = [mp.mpf(0)]*6
    zoo = [mp.zeta(j) for j in (2,3,4)]
    for j in range(-4*invstep,4*invstep+1):
        v = mp.mpf(j)/invstep
        q = mp.exp(-mp.pi*mp.sinh(v))
        t,tm = 1/(1+q),q/(1+q)
        den = tm+(1-z)*t
        x = tm/den
        weight = mp.pi*mp.cosh(v)*tm*t/invstep*(t*x)**2/(2*den)
        a,b = (1-z)*t/den,z*t*x
        for y,w,count in ((a,b,1),(b,a,2)):
            T3 = y/tm+tm/y+2*w/(y*tm)
            f,g = ibp_vv.antenna_h0(y,tm,w)
            values = fn(mp.log(y),mp.log(tm),mp.log(w),*zoo,f/T3,g/T3)
            for k,value in enumerate(values):
                out[k] += count*weight*T3*value
    return out

def mpv(a):
    return mp.mpf(a.mid()) if isinstance(a,arb) else mp.mpf(a)

def gap(a,b):
    return max(abs(mpv(x)-mpv(y)) for x,y in zip(a,b,strict=True))

def vec(seq):
    return [mp.nstr(mpv(x),38) for x in seq]

def check(full=False,digits=18):
    tbl = hard.archive()
    assert all(build.sha(hard.ROOT/'results'/k)==v for k,v in tbl['sha256'].items())
    words = hard._engine._plans()[1]
    op = tbl['bases']['operator']
    report = dict(scope=tbl['scope'],columns=hard.COLORS,sha256=build.sha(hard.TABLE),
                  inputs=tbl['sha256'],blocks=len(tbl['rows']),rational_functions=len(tbl['coefficients']),
                  records=sum(len(row) for *_,rec in tbl['rows'] for row in rec),gpl_words=len(words),
                  max_weight=max(map(len,words)),operator_basis=len(op['basis']),operator_edges=len(op['edges']),
                  symbolic_checks=tbl['checks'],Fff='(680/81-8*pi^2/27) * tree(z)',points={})
    setup()
    # Rerun the coefficient comparisons against the raw amplitude polynomials.
    assert build.matched()!=0
    qq = read('amplitude_qqg_angles')['points']
    gg = {mp.mpf(x['z']):x['quadrature104'] for x in read('amplitude_ggg')}
    old = read('ibp_raw')['points']
    zs = (hard.ROOT/'data/nine_z.txt').read_text().split() if full else ['0.5']
    for z in zs:
        start = perf_counter()
        r = hard.enclose(z,digits,True)
        q = r['total']
        assert q.shape==(7,) and all(x.rad()<arb(10)**(-digits) for x in q)
        h = old[z]['invsteps'][0]+2
        direct_old,direct_new = direct(z,h-4),direct(z,h)
        cat = list(map(mp.mpf,old[z]['catani_finite']))
        sing = (mp.mpf(qq[z]['S']['series']),mp.mpf(gg[mp.mpf(z)]))
        target = [a+b for a,b in zip(direct_new,cat,strict=True)]+[sum(sing)]
        p,g = ibp_three.tree(z)
        fff = (mp.mpf(680)/81-8*mp.pi**2/27)*(p+2*g)
        dev = dict(operator_antenna=gap(r['operator'],direct_new),grid=gap(direct_old,direct_new),
                   catani_legacy=gap(r['catani'],cat),qqg_legacy=gap([r['qqg']],sing[:1]),
                   ggg_quadrature=gap([r['ggg']],sing[1:]),Fff_tree=gap(q[5:6],[fff]),
                   total=gap(q,target))
        print(z,{k:mp.nstr(v,5) for k,v in dev.items()},round(perf_counter()-start,2),flush=True)
        assert max(dev.values())<mp.mpf('1e-9')
        assert max(dev[k] for k in ('operator_antenna','Fff_tree','ggg_quadrature'))<mp.mpf('1e-18')
        report['points'][z] = dict(total=vec(q),operator=vec(r['operator']),catani=vec(r['catani']),
                                   Sqqg=vec([r['qqg']])[0],Sggg=vec([r['ggg']])[0],
                                   radius=max(x.rad() for x in q).str(10),workdigits=r['workdigits'],
                                   invsteps=[h,h-4],direct_antenna=vec(direct_new),
                                   abs_deviation={k:mp.nstr(v,12) for k,v in dev.items()})
    return report

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    parser.add_argument('--save',action='store_true')
    args = parser.parse_args()
    with ctx.workdps(68),mp.workdps(55):
        result = check(args.full)
        if args.save:
            if not args.full:
                raise ValueError('use --full for the published table')
            path = hard.ROOT/'results/v20hard.json'
            path.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
