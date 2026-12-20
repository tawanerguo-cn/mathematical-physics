import sys
from pathlib import Path
import mpmath as m
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import amplitude_gpl as gp
import amplitude_ggg as ag
from amplitude_checks import spinors,rational_test


def test_ggg_symmetric_point():
    with m.workdps(35):
        x,y,w=m.mpf('.2'),m.mpf('.3'),m.mpf('.5')
        p,f=spinors(x,y,w)
        assert abs(p-2)<m.mpf('1e-30')
        assert abs(f-ag.single(x,y,w))<m.mpf('1e-30')
        assert abs(ag.H(x,y,w)-ag.H(y,x,w))<m.mpf('1e-30')
        assert ag.singlet_factor(nc=2)==0 and ag.singlet_factor(charges=[1,-1])==0
        assert abs(ag.singlet_factor()-m.mpf(40)/99)<m.mpf('1e-30')


def test_ggg_exact_GPL():
    with m.workdps(35):
        x=m.mpf('.5')
        assert abs(gp.stripped(x,digits=15)-ag.direct(x,26))<m.mpf('1e-16')
        assert rational_test(x,m.mpf('.31'))<m.mpf('1e-25')

if __name__=='__main__':
    test_ggg_symmetric_point()
    test_ggg_exact_GPL()
    print('ggg spinors, Bose symmetry, colors, integral and GPL reduction passed.')
