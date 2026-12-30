"""Apply the same exact Euler-sum identities to the degree-two H3 moment."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20h3fp_report import *


def report():
    raw=hc.read('v20hard_c')
    old=hc.read('v20hard_moments')['moments']['C']
    expr={c:s.sympify(raw['expression'][c])for c in COLORS}
    symbols=set().union(*(q.free_symbols for q in expr.values()))
    assert len(symbols)==raw['symbols']
    rules=alternating(symbols)
    table={k:s.expand(x.xreplace(rules))for k,x in expr.items()}
    rest=set().union(*(q.free_symbols for q in table.values()))
    out=dict(columns=COLORS,weight=raw['weight'],input_GPLs=len(symbols),
        source='v20hard_c.json',sha256=sha256((RESULTS/'v20hard_c.json').read_bytes()).hexdigest(),
        remaining_GPLs=sorted(map(str,rest)),notation='Gabc = G(a,b,c;1), M=-1. Kernels dt/(t-a).',
        expression={},decimal={},abs_gap_to_arb_midpoint={},abs_gap_to_input_decimal={})
    for i,c in enumerate(COLORS):
        x=table[c]
        num=value(x)
        dev=abs(num-s.Rational(raw['decimal'][c]))
        assert dev<s.Rational(1,10**36)
        with ctx.workdps(80):
            assert arb(old['vector'][i]).contains(arb(str(num)))
        print(c,x,'gap',dev.evalf(4),flush=True)
        out['expression'][c]=str(x)
        out['decimal'][c]=str(num)
        out['abs_gap_to_arb_midpoint'][c]=str(abs(num-s.Rational(old['midpoints'][i])).evalf(8))
        out['abs_gap_to_input_decimal'][c]=str(dev.evalf(8))
    save(RESULTS/'v20h3fp_C.json',out)
    return out


if __name__=='__main__':report()
