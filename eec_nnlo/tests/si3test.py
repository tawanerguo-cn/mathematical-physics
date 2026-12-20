"""Run via python tests/si3test.py with PYTHONPATH=build/lib:src."""
import json
from si3spectrum import ROOT
from si3cut import sphere,qform
from si3verify import direct
from si3series import nodes
import numpy as np
import math
from mpmath import mp
def load(name):
    return json.loads((ROOT/('results/si3'+name+'.json')).read_text())
def test_kernel():
    P=load('verify')
    assert len(P)==7 and max(p['abs_difference'] for p in P)<8e-12
    x,y,z=.51,.38,.4
    a=3*sphere(x,y,z)[0]
    b=qform(x,y,z)
    c,_=direct(x,y,z,24,12)
    assert max(abs(a-b),abs(b-c),abs(c-P[0]['scalar_matrix']))<2e-10
def test_moments():
    n=12
    with mp.workdps(45):
        t=[[mp.mpf(x) for x in r.split()] for r in nodes(n).splitlines()]
        for k in range(4):
            for j in range(n):
                a=mp.fsum(w[k+1]*w[0]**j for w in t)
                b=mp.mpf((-1)**k*math.factorial(k))/(j+1)**(k+1)
                assert abs(a-b)<mp.mpf('1e-40')
def test_spectrum():
    P=load('spectrum')['rows'];Q=load('series')['rows']
    assert len(P)==len(Q)==9
    for a,b in zip(P,Q):
        assert a['z']==b['z']
        assert abs(a['pull'])<1.57
        assert float(b['abs_diff'])<1.1e-14
        assert abs(float(a['values'][-1])-float(b['values'][-1][-1]))<1.1e-14
    assert abs(float(Q[4]['values'][-1][-1])-.009539747598353896)<2e-16
    t=load('tail')
    assert abs(mp.mpf(t['tail']['126'])-mp.mpf(t['tail']['104']))<2e-16
    assert max(float(x) for p in t['point_checks'] for x in p['weighted_cell_errors'])<5e-26
def test_matrix():
    h=load('check')
    assert h['symmetry'] and not any(h['combined_v_poles'])
    assert min(h['chi_order'].values())==-4
    assert len(h['chi_order'])==len(load('matrix')['matrix'])==38
def test_small():
    from fractions import Fraction
    import si3const
    P=load("small")
    Q=load("const")
    assert P['negative_powers']==[0,0]
    assert [P[k]['exact'] for k in ('log2','log1')]==Q['independent_logs']
    assert len(Q['gpl_words'])==21
    words={tuple(w):Fraction(q) for w,q in Q['gpl_words']}
    assert str(si3const.total(words))==Q['exact']
    with mp.workdps(48):
        c=mp.mpf(Q['decimal'])
        assert abs(c-mp.mpf('0.0043886931972013166239465210778322152'))<mp.mpf('1e-37')
        h=load("smallcheck")
        errs=[abs(mp.mpf(p['remainder'])-c) for p in h]
        assert all(a>b for a,b in zip(errs,errs[1:])) and errs[-1]<mp.mpf('1.4e-9')
if __name__=='__main__':
    for f in (test_kernel,test_moments,test_spectrum,test_matrix,test_small):
        f()
        print(f.__name__,'ok')

def test_gpl():
    d=load("radial")
    assert d["terms"]==len(d["words"])==683
    assert max(len(w)+len(s) for w,s,h in d["words"])==4
    assert max(float(i["diff"]) for i in load("radialcheck"))<1.6e-14
    c=load("connect")
    assert len(c["basis"])==739 and sum(map(len,c["connection"]))==3634
    assert all(len(c["basis"][i][0])+len(c["basis"][i][1])==len(c["basis"][j][0])+len(c["basis"][j][1])+1
        for i,r in enumerate(c["connection"]) for j,k,a,b in r)
    a=load("gplcheck")
    assert len(a)==9 and max(float(r["values"][-1]["absdiff"]) for r in a)<4e-13
    assert float(load("hermitecheck_small")["diff"])<2e-27
    assert float(load("hermitecheck")["diff"])<2e-30
    h=load("hermite_1_2")
    assert h["states"]==739 and h["identity_checked"] and len(h["simple"])>0
if __name__=='__main__':
    test_gpl()
    print('test_gpl ok')
