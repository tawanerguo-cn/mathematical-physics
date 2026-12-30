"""Check exact 21 H3 values by independent Arb evaluation and conservation."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from math import factorial
from flint import arb,ctx
from v20h3fp import hc,s,COLORS,save,RESULTS,sha256


def period(N):
    # G(0,1,1,1,1,-1;1)=G(2,0,0,0,0,1;1)
    # = sum_n 2^(-n) int_0^1 x^(n-1) Li5(x) dx.
    z=[None,None]+[arb(k).zeta()for k in range(2,6)]
    H=arb(0)
    val=arb(0)
    for n in range(1,N+1):
        H+=arb(1)/n
        I=H/n
        for j in range(2,6):I=(z[j]-I)/n
        assert I>0
        val+=arb((1,-n))*I
    tail=z[5]*arb((1,-N))/(N+1)
    return val+arb(0,tail)


def exact_ball(x,basis):
    if x.is_Rational:return arb(int(x.p))/int(x.q)
    if x in basis:return basis[x]
    if x.is_Pow:
        assert x.exp.is_Integer
        return exact_ball(x.base,basis)**int(x.exp)
    if x.is_Add:return sum((exact_ball(t,basis) for t in x.args),arb(0))
    assert x.is_Mul,x
    val=arb(1)
    for term in x.args:val*=exact_ball(term,basis)
    return val


def check():
    first=hc.read('v20h3fp')
    second=hc.read('v20h3fp_C')
    controls=hc.read('v20hardff_moments')
    moments=hc.read('v20hard_moments')['moments']
    closed=hc.read('v20closed')['colors']
    for f,dig in first['sha256'].items():assert sha256((RESULTS/f).read_bytes()).hexdigest()==dig
    assert sha256((RESULTS/second['source']).read_bytes()).hexdigest()==second['sha256']
    data={**first['expression'],'C':second['expression']}
    g=period(320)
    assert g.rad()<arb('1e-93')
    b={s.pi:arb.pi(),s.zeta(3):arb(3).zeta(),s.zeta(5):arb(5).zeta(),s.log(2):arb(2).log(),
       s.Symbol('G01111M'):g}
    for n in [4,5,6]:b[s.polylog(n,s.S.Half)]=arb('0.5').polylog(n)
    out={'G01111M':g.str(91),'period_terms':320,'checked':{},'conservation':{}}
    for name,D in data.items():
        out['checked'][name]={}
        if name!='C':out['conservation'][name]={}
        for i,c in enumerate(COLORS):
            X=s.sympify(D[c])
            if name!='C':
                assert not X.free_symbols and not X.has(s.polylog,s.log,s.Float)
            a=exact_ball(X,b)
            old=arb(moments[name]['vector'][i])
            assert old.contains(a),(c,name,old,a)
            assert a.rad()<arb('1e-89')
            out['checked'][name][c]=dict(enclosure=a.str(82),old_contains_new=True,
                  abs_midpoint_gap=abs(a-arb(moments[name]['midpoints'][i])).str(9))
            if name=='C':continue
            d=closed[c]['distribution']
            Y=s.sympify(first['required_H45'][name][c])
            def plus(edge):
                return sum((-1)**k*factorial(k)*s.sympify(q)for k,q in enumerate(d[edge]))
            phi1=s.sympify(d['mu1'])+plus('small')-plus('back')
            ref=phi1 if name=='M1'else s.sympify(d['mu0'])-phi1
            assert s.expand(ref-X-Y)==0
            if c in ('S','Fff'):
                assert s.expand(s.sympify(controls['H45'][name][c]['H45_exact'])-Y)==0
            if c=='Fff':
                assert s.expand(s.sympify(controls[c][name]['H3'])-X)==0
                assert s.expand(s.sympify(controls[c][name]['H4'])-Y)==0
                assert controls[c][name]['H5']=='0'
            out['conservation'][name][c]=dict(plus_and_regular_difference='0',H45=exact_ball(Y,b).str(70))
    save(RESULTS/'v20h3fp_check.json',out)
    print('21 strict Arb inclusions, 14 symbolic identities. G01111M',g.str(65))


if __name__=='__main__':
    with ctx.workdps(112):check()
