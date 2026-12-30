"""Exact-table and finite-angle checks of the qqg VV antenna and singlet."""
import json
from pathlib import Path
import sys
from collections import Counter
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from amplitude_qqg import g20,stripped,pointF,G20,reduction,LD
from amplitude_antenna import tables,color_components,Cqqg_NS_antenna
from amplitude_angle import exact_projection,evaluate,ggg_angle

def check_projection():
    assert Counter(g20())==Counter(tables()['G20'])
    for c in 'SABCDEF':
        assert exact_projection(c)['violations']==0

def check_connection():
    y,w=LD('.2'),LD('.3')
    dy,dw=LD('.6'),LD('-.2')
    p=np.array([y,w,1-y-w,1-y,1-w,y+w,1+w])
    dp=np.array([dy,dw,-dy-dw,-dy,-dw,dy+dw,dw])
    h=LD('1e-6')
    for c in 'SABCDEF':
        F=pointF(y,w,channel=c)
        df=(pointF(y+h*dy,w+h*dw,channel=c)-pointF(y-h*dy,w-h*dw,channel=c))/(2*h)
        rhs=np.zeros_like(F)
        for k,i,j,b in reduction(c)[2]:
            rhs[i]+=b*F[j]*dp[k]/p[k]
        assert max(abs(rhs-df))<LD('3e-9')

def check_angles():
    data=json.loads((ROOT/'results'/'amplitude_qqg_angles.json').read_text())['points']['0.5']
    for c in 'SABCDEF':
        v=stripped('0.5',channel=c)
        assert abs(v-LD(data[c]['series']))<LD('3e-12')
        assert abs(evaluate('0.5',c)-v)<LD('5e-10')
    gc=json.loads((ROOT/'results'/'amplitude_ggg.json').read_text())
    assert abs(ggg_angle('.5')-LD(next(k['ggg_stripped'] for k in gc if LD(k['z'])==LD('.5'))))<LD('5e-10')
    assert abs(Cqqg_NS_antenna('.5')-LD('1370.2567316772360441'))<LD('1e-10')
    s=LD('.375')
    val=stripped('.5')
    alt=(stripped('.5',split=s)+stripped('.5',split=(1-s)/(1-LD('.5')*s)))/2
    assert abs(val-alt)<LD('2e-12')

def test_all():
    check_projection()
    check_connection()
    check_angles()
if __name__=='__main__':
    test_all()
    print('OK: exact EERAD3-G20 comparison, seven dlog systems, fixed-angle GPL, color and detector exchange.')
