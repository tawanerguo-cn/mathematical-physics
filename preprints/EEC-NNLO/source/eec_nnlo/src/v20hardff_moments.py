"""Endpoint finite parts and C moment of the matched Fff channel.

The numerical path integrates the explicit four-body formula. No contact
or conservation moment is used as input to the angular quadrature.
"""
import json
from math import ceil,factorial
from time import perf_counter
from flint import arb,acb,acb_poly,ctx
import sympy as sp
import v20hardff as ff

WEIGHTS = ('M0','M1','C')
COLS = ('FFF','FFA','FAA','FFf','FAf','Fff','S')
K = sp.Rational(680,81)-8*sp.pi**2/27
TREE = (sp.Rational(23,48),sp.Rational(11,4)+sp.zeta(2),4*sp.pi**2-33)

def exact():
    """Compute the four-body C and forward FP from pre-renormalization spectral moments."""
    nu = sp.Symbol('nu')
    data = ff.read('moments_v0')
    v = {k:sp.sympify(data[k]) for k in ('inclusive','ps','ss_const','ss_log','bulk_fp_series')}
    fp = sp.expand(v['inclusive']-(v['ps']+v['ss_const'])/nu+v['ss_log']/nu**2)
    assert sp.expand(fp-v['bulk_fp_series'])==0
    A,L,M = [fp.coeff(nu,i) for i in (-1,0,1)]
    shift = sp.Rational(145,18)-sp.zeta(2)
    def four(a,l,m):
        return sp.expand(sp.Rational(8,9)*(m-5*l/3-shift*a))
    assert A==TREE[0]
    m0 = four(A,L,M)
    # The separate PP moments refer to Q0=R, Q1=-L, Q2=M.
    pp = ff.read('ibp_moments')
    pp = [sp.sympify(pp['6z^(1+0)(1-z)*Q'+str(i)]['exact']) for i in range(3)]
    A,L,M = [sp.sympify(t['exact']) for t in ff.read('moments_exact')['raw']]
    assert sp.expand(A+pp[0]-TREE[2])==0
    cm = sp.expand(four(A,L,M)+four(pp[0],-pp[1],pp[2]))
    assert sp.expand(cm+K*TREE[2]-sp.sympify(ff.read('moments_exact')['total'][2]['exact']))==0
    row = ff.read('v20end')['Fff']
    r = sp.sympify(row['total'])/2
    assert sp.expand(m0+K*TREE[0]-r+sp.sympify(row['v0']))==0
    m1 = sp.expand(r-sp.sympify(row['v1'])-K*TREE[1])
    return (m0,m1,cm)

def targets():
    """Conservation targets for H4+H5. Retain any unknown W explicitly."""
    end = ff.read('v20end')
    moments = ff.read('v20hard_moments')['moments']
    qq,gg = ff.read('amplitude_qqg_contact'),ff.read('moments_ggg')
    half = (sp.sympify(qq['inclusive']['expression'])+sp.sympify(gg['inclusive']['exact']))/2
    self_ = sp.sympify(qq['self']['expression'])+sp.sympify(gg['self_contact']['exact'])
    values = {}
    for w,key in enumerate(('M0','M1')):
        rows = {}
        for i,col in enumerate(COLS):
            r = end[col]
            open_fp = sp.expand(sp.sympify(r['total'])/2-sp.sympify(r['v'+str(w)]))
            # Verify the global plus subtraction against the ordinary moments.
            bulk = sp.sympify(r['mu0'])-sp.sympify(r['mu1']) if w==0 else sp.sympify(r['mu1'])
            plus = sum((1 if label==('back' if w==0 else 'small') else -1)*sum(
                sp.sympify(x)*(-1)**j*factorial(j) for j,x in enumerate(r[label])) for label in ('small','back'))
            assert sp.expand(open_fp-bulk-plus)==0
            match = arb(moments[key]['vector'][i])
            rem = None
            if col in ('S','Fff'):
                hard = (half-self_ if w==0 else half) if col=='S' else K*TREE[w]
                assert match.contains(arb(str(hard.evalf(62))))
                rem = str(sp.expand(open_fp-hard))
            unknown = sorted(open_fp.free_symbols,key=str)
            assert not unknown or (w==0 and str(unknown[0])=='W_'+col and open_fp.coeff(unknown[0])==sp.Rational(1,48))
            const = open_fp.subs({t:0 for t in unknown})
            x = arb(str(const.evalf(60)))-match
            rows[col] = dict(physical_open_fp=str(open_fp),H45_exact=rem,H45_constant=x.str(38),
                             H45_additive_unknown=str(open_fp-const))
        values[key] = rows
    return values

def _transport(words,start,end,boundary,N):
    """Advance the PS HPLs by one positive scaled Taylor step."""
    h = end-start
    origin = start.is_zero()
    kernel = {}
    ratio = arb(0)
    for k in (-1,0,1):
        if origin and k==0:
            continue
        r = h/(ff.POLES[k]-start)
        ratio = max(ratio,r.abs_upper())
        a = -r
        coeff = []
        for i in range(N):
            coeff.append(a)
            a *= r
        kernel[k] = acb_poly(coeff)
    assert ratio<arb('0.5')
    cap = max(x.abs_upper() for x in boundary.values())
    err = arb(0,cap*ratio**(N+1)/(1-ratio))
    out = {():acb(1)}
    current = {():acb_poly([1])}
    for word in words:
        tail = current[word[1:]]
        if origin and word[0]==0:
            p = tail.right_shift(1)
        else:
            p = (kernel[word[0]]*tail).truncate(N)
        current[word] = p.integral()+boundary[word]
        out[word] = current[word](acb(1))+acb(err,err)
    return out

def quadrature(max_t=80,den=2):
    """Trapezoid in logit z. The returned radii cover point evaluation only."""
    from v20vv import _regular_closure
    start = perf_counter()
    words = _regular_closure(ff.WORDS)
    initial = {w:acb(0) for w in words}
    initial[()] = acb(1)
    def lp():
        L = sp.Symbol('L')
        source = ff.read('nf2_limits')['sum']
        for k in ('z0_LP','z1_LP'):
            q = sp.Poly(sp.sympify(source[k]),L)
            yield [arb(str(x.evalf(65)))+arb(0,'1e-60') for x in q.all_coeffs()]
    def poly(coeff,t):
        r = arb(0)
        for a in coeff:
            r = r*t+a
        return r
    small,back = lp()
    values = []
    a = arb(0)
    gp = initial
    k3 = arb(680)/81-8*arb.pi()**2/27
    for i in range(-max_t*den,max_t*den+1):
        t = arb(i)/den
        x = (t/2).exp()
        z = x*x/(1+x*x)
        if x<arb('0.49'):
            # Advance from zero. PS rational functions grow at most like x^-18.
            n = 20+ceil(110/(-float(t)/2))
            gp = _transport(words,arb(0),x,initial,n)
        else:
            gp = _transport(words,a,x,gp,174)
        a = x
        r = ff._assemble(z,gp)
        M,L = (1-z).log(),z.log()
        v = sum(r['H4'])
        f = [z*(1-z)**2*v-(1-z)*(poly(small,L)-3*k3/4),
             z*z*(1-z)*v-z*(poly(back,M)+k3*(M+arb(3)/2)),
             6*(z*(1-z))**2*v]
        assert all(q.is_finite() and q.rad()<arb('1e-21') for q in f),(i,f)
        values.append(f)
        if i%(20*den)==0:
            print('logit',i//den,'sec',round(perf_counter()-start,2),flush=True)
    out = {}
    for m,d in [(max_t,den),(max_t,den//2),(max_t-20,den)]:
        grid = values[(max_t-m)*den:(max_t+m)*den+1:den//d]
        out[f'{m}/{d}'] = [((u[0]+u[-1])/2+sum(u[1:-1]))/d for u in zip(*grid)]
    return out

def make():
    with ctx.workdps(380):
        expected = exact()
        limits = targets()
        direct = quadrature()
        cmp = {}
        for grid,row in direct.items():
            gaps = [abs(x-arb(str(y.evalf(70)))) for x,y in zip(row,expected)]
            print(grid,[x.str(8) for x in gaps],flush=True)
            cmp[grid] = dict(H4=[x.str(40) for x in row],abs_gap=[x.str(8) for x in gaps])
        assert max(abs(x-arb(str(y.evalf(70)))) for x,y in zip(direct['80/2'],expected))<arb('1e-11')
        return dict(conventions='Born dz a^3, M0 FP (1-z), M1 FP z, C 6z(1-z); no contact terms',
                    Fff={k:dict(H3=str(sp.expand(K*a)),H4=str(m),H5='0',total=str(sp.expand(K*a+m)),
                                H4_decimal=str(m.evalf(42)),total_decimal=str((K*a+m).evalf(42)))
                         for k,a,m in zip(WEIGHTS,TREE,expected)},H45=limits,
                    logit_quadrature=cmp,
                    error_scope='Grid label cutoff/steps_per_unit. Radii cover integrand arithmetic, not quadrature error.')

if __name__=='__main__':
    report = make()
    (ff.ROOT/'results/v20hardff_moments.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
