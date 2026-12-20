"""Independent comparisons for the bare one-loop splitting projection."""
import json
from collections import Counter
from pathlib import Path
import sympy as s
import v20rvjet_ecalc as jet
from v20rvjet_mixed import mixed,spherical
from v20rvjet_scalar import get
from v20rvjet_rotate import standard,solve2
from v20rvjet_line import eligible

def read(stem):
    return json.loads((jet.results/(stem+'.json')).read_text(encoding='utf-8'))
def close(x,y,tol):
    assert abs(float(x-y)) < tol*(1+abs(float(y))),(x,y)
def check_catalogue():
    n=0;hist=Counter();mask=Counter()
    for c,E,N,P in jet.rows():
        n+=len(P);hist[c]+=1
        if max(E+N)<8:kind='split'
        elif eligible(E,N):kind='line'
        elif standard(E,N):kind='rotate'
        elif N==(0,3)and c=='FFf':kind='mixed'
        elif N==(0,3,7,15)and c=='FFf':kind='eik'
        else:kind='rest'
        mask[c,kind]+=1
    assert n==167643 and hist==dict(FFF=134,FFA=209,FAA=209,FFf=17,FAf=52,Fff=3)
    assert [mask['FFf',k]for k in ('split','line','rotate','mixed','eik','rest')]==[5,5,2,3,2,0]
    assert [mask['Fff',k]for k in ('split','line','rest')]==[1,2,0]
    n=0
    for c,N,(core,k,X,Z,A,nu,eta),p in get():
        n+=1
        assert sum(core)-k-A==-2 and sum(X)-sum(Z)-sum(eta)-len(eta)==1
        assert len(nu)+len(eta)==len(N)
    assert n==53998
def check_preexisting():
    e=s.Symbol('e')
    ref=read('v20end_barnes')
    line=read('v20rvjet_line')['values']
    for c,expr in [('Fff',s.sympify(ref['3']['K'])),('FFf',sum(s.sympify(ref['FFf'][kind]) for kind in ['PS_virtual','SS_virtual']))]:
        for i,p in enumerate(range(-6,2)):
            keys=['Fff_full'] if c=='Fff'else ['I_0_1_3','X_0_1_3']
            value=sum(s.Float(line[k][c][i],32)for k in keys)*16*(-1)**i
            close(value,s.N(s.expand(expr).coeff(e,p),32),1e-14)
def check_isolated():
    tables=[read('v20rvjet_'+name)['values']for name in ('line','rotate','mixed')]
    ref=read('v20rvjet_split')['values']['total']
    for c in ('Fff','FFf'):
        for i in range(8):
            value=sum(s.Float(tab['isolated'][c][i],32) for tab in tables if c in tab['isolated'])
            close(value,s.Float(ref[c][i],32),2e-14)
def check_systems():
    jet.ctx.prec=240
    b=jet.C('.024')
    h=1+b
    a,p=2+3*b,1-3*b
    z=spherical(h,a,p,jet.C(0),120).v[0,0]
    w=jet.gauss(-a,-p,h).v[0,0]*jet.B(h+a,h+p)
    assert abs(z-w)<1e-26
    for j in (0,1):
        ij=(2,0)if j else None
        F,R=jet.double_push(b,1,1,2,j,2,ij,148)
        assert abs((R*F.v)[0,0]-jet.direct(b,1,1,2,2,72,ij))<1e-16
    x=solve2(b,131,lambda n:n[0]=='Fff')
    path=next((jet.results/'v20rvjet_linepts').glob('*n16_*j0.json'))
    ref=json.loads(path.read_text(encoding='utf-8'))['values']
    for i,k in enumerate(('isolated','connected')):
        assert abs(x['Fff',i,(0,3)]-jet.C(*ref[k]['Fff']))<1e-13
def check_sum():
    tables=[read('v20rvjet_'+name)for name in ('split','line','rotate','mixed','eik')]
    for c,row in tables[-1]['partial_total'].items():
        for i,v in enumerate(row):
            total=s.Float(tables[0]['values']['total'][c][i],30)
            for tab in tables[1:4]:
                total+=s.Float(tab['values']['connected'].get(c,['0']*8)[i],30)
            if c=='FFf':total+=s.Float(tables[-1]['values']['total'][i],30)
            close(total,s.Float(v,30),5e-18)
            if c in ('FFf','Fff'):
                close(16*(-1)**i*total,s.Float(tables[-1]['K3q3_epsilon'][c][i],30),1e-16)
def test_jet():
    check_catalogue()
    check_preexisting()
    check_isolated()
    check_systems()
    check_sum()
if __name__=='__main__':
    test_jet()
    print('v20rvjet projection checks passed')
