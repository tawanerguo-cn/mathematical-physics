"""Audit both color directions and both axial orders of cut 2."""
from v20jpent_xr import *
from pathlib import Path
def vector(n):
    T=json.loads((results/('v20'+n+'.json')).read_text(encoding='utf8'))
    return s.Matrix([s.sympify(T[str(k)])for k in range(-6,2)])
def direct(i,h=0,r=0):return vector(f'jpent_xr{i}_{h}_{r}')
def old(n):return vector('jpent_'+n)
def test():
    for i in range(4):assert direct(i)==direct(i,0,1)
    for i in range(2):assert direct(i,1)==direct(i,1,1)
    U,V,Z,Z0,H=[vector('jric_i2'+n)for n in ('0','v','z','z0','r')]
    assert direct(0)==U+Z0 and direct(1)==H and direct(2)==V and direct(3)==Z
    assert U+V==old('last_cut2det1v')
    assert Z0+Z==old('last_cut2det1z')
    assert direct(0,1)==old('rpole_cut2regular')==vector('jric_i2p0')
    assert direct(1,1)==vector('jric_i2pr')
    w=direct(1)-old('last_cut2det1r')
    v=direct(1,1)-old('rpole_cut2h')
    assert w[4]==s.S.Half and v[4]==s.Rational(9,4)
    data={'XY_vs_YX':6,'alpha_cancel_vs_separate':6,'conditional_matches':['FAA V+unit','FAA Z+unit','FFF-2FAA unit'],
        'direct_minus_superseded':{n:dict(zip(range(-6,2),map(str,k)))for n,k in [('FAA H4(r)-1',w),('FFF-2FAA H4(r)-1',v)]}}
    t=json.loads((results/'v20jpent_all48.json').read_text(encoding='utf8'))
    assert len(t['families'])==48
    for c,row in t['A3_RV_b'].items():
        assert row['-6']==row['-5']=='0'
        for raw in row.values():
            a=s.sympify(raw)
            assert not (a.free_symbols or a.has(s.log,s.polylog))
    (results/'v20jpent_xrcheck.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':test()

