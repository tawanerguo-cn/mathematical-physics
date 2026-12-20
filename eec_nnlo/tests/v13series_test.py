from v13series import root,solve,fl,json,arb
src=json.loads((root/'results/v13series.json').read_text())
assert len(src['points'])==9
for z,r in src['points'].items():
    assert r['radius']<1e-14 and r['tail']<1e-16 and r['vs_gauss_scaled']<1e-13
with fl.ctx.workprec(162):
    r=src['points']['0.5']
    N,b,a=solve('0.5',goal=10)
    assert N<r['n'] and b<arb('1e-10')
    for v,w in zip(a,r['intervals'],strict=True):assert v.overlaps(arb(w))
print('convergent angular transform and interval tail pass')
