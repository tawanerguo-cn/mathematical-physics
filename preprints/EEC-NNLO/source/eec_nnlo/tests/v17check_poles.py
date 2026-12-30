"""Smoke-test three bare pole coefficients; no regeneration needed."""
from v17check import load,pair_prediction,s,evaluator,at,mp
from v17check_double import series
def run():
    mp.dps=35
    v=load('v17check')
    assert pair_prediction()==[[s.sympify(a) for a in w] for w in v['hard_weights']]
    assert v['moment_error']<1e-18
    f=evaluator([[s.sympify(a) for a in row] for row in v['angular']])
    x='0.5'
    p=at(f,x)
    q=series(x,72)
    for i,(vals,ref) in enumerate(zip(p,load('v12angles')['points'][x]['RR'])):
        for r,t in zip(vals+[q[i] if i<5 else 0],ref):assert abs(r-t)<1e-10
    moment=load('v17check_moment')
    assert max(abs(u-v) for u,v in zip(moment['fine'],moment['coarse']))<1e-7
    assert max(abs(float(s.sympify(u))-v) for u,v in zip(moment['fermion_exact'],moment['fine'][3:5]))<1e-9
    print('v17check OK')
if __name__=='__main__':run()
