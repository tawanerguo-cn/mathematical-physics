"""Assemble the physical FFf C moment in the common-virtuality scheme."""
from pathlib import Path
import json,sys
import numpy as np
import sympy as s
from math import factorial
from loc3 import moment
root=Path(__file__).resolve().parents[1]
dest=root/'results'
def read(stem):return json.loads((dest/(stem+'.json')).read_text(encoding='utf8'))
def write(stem,x):
    (dest/(stem+'.json')).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n',encoding='utf8')
def tree(k):
    return s.expand(-12*(-1)**k*factorial(k)/s.Integer(2)**(k+1)
                   +12*(-1)**k*factorial(k+1)*(2*s.zeta(k+2)-2-s.Integer(2)**(-k-2)))
def inputs():
    A,L,M,N=map(tree,range(4))
    assert [A,L,M]==[moment(k)for k in ('A','logS','logS2')]
    D,H,F=[moment(k)for k in ('D3','H0','F0')]
    V=s.sympify(read('ab_secondary_moments')[0]['subtotal'])
    BF=-2728*s.zeta(3)/35-7*s.pi**2+s.Rational(18759,140)
    Delta=s.expand(s.Rational(2,3)*(-N/3+3*M/2-(5-s.pi**2/3)*L-(6*s.zeta(3)+s.pi**2/2-s.Rational(19,2))*A))
    base=s.expand(V+s.Rational(3,2)*BF+D-s.Rational(10,9)*(H+F)+Delta)
    terms=dict(V=V,threehalf_Bf=s.Rational(3,2)*BF,D3=D,H0=H,F0=F,logS3=N,Delta_M=Delta,base_without_exchange_including_Delta=base)
    terms.update(change_of_mass=-s.Rational(28,9)*s.zeta(3)-s.Rational(226,27)*s.zeta(2),contact_pole=s.Rational(28,9)*s.zeta(2))
    poles=dict(H=s.Rational(2,3)*H,R_3=s.expand(4*A/3),R_2=s.expand(2*(2*L-3*A)/3),R_1=s.expand(2*(F+M-3*L+(5-s.pi**2/3)*A)/3))
    return terms,poles
def part(k,label):
    if label.startswith('ref:'):
        seq=label[4:].split('+')
        tables=[read('v20cmab_refine_'+k+'_'+key)for key in seq]
        d={}
        for table in tables:d.update(table)
        assert len(d)==dict(P=122,q=84,gluon=112)[k]
        return np.asarray([d[str(j)]['data']for j in range(len(d))])
    x=read('v20cmab_'+k+'_'+label)
    assert x['charts']==x['count']==len(x['values'])
    v=np.asarray(x['values'])
    assert np.array_equal(v.sum(0),np.asarray(x['total']))
    return v
def assemble(label,four='26',exchange=None):
    T=part('T',four).sum(0);H=part('H',four).sum(0)
    P=part('P',label).sum(0);q=part('q',label).sum(0);g=part('gluon',label).sum(0)
    terms,poles=inputs()
    r=T[0]+T[1]+P.sum(0)+q.sum(0)+g.sum(0)
    r[-2]+=float(terms['contact_pole'])
    r[-1]+=float(terms['change_of_mass'])
    mass_check=dict(pole=4*T[2,-2]*np.pi**2/6-float(terms['contact_pole']),finite=4*T[3,-2]-float(terms['change_of_mass']))
    h=H.sum(0)
    def residual(v,terms):
        a=v[:-1].copy()
        for i,w in enumerate(terms):a[i-len(terms)]-=float(w)
        return a.tolist()
    if exchange is None:exchange=read('v20cmab_exchange')['value']
    B=float(terms['base_without_exchange_including_Delta'])-2*exchange
    return dict(five=label,four=four,terms=dict(base=B,H_PP=H[0,-1],H_PS=H[1,-1],H_SS=H[2,-1],soft=T[0,-1],collinear=T[1,-1],
                change_of_mass=float(terms['change_of_mass']),real_PP=P[0,-1],real_PG=P[1,-1],real_PS_quark=q[0,-1],real_PS_gluon=g[0,-1],real_SS=q[1,-1]),
                contact_residual=mass_check,virtual=h.tolist(),real=r.tolist(),value=float(B+h[-1]+r[-1]),X=exchange,
                H_residual=residual(h,[poles['H']]),real_residual=residual(r,[poles['R_'+j]for j in '321']))
def verify_exact():
    from loc3_mom import nlo_moment
    terms,_=inputs()
    assert not s.expand(nlo_moment('BNf',0)*s.Rational(3,2)-terms['threehalf_Bf'])
if __name__=='__main__':
    if 'exact'in sys.argv:verify_exact()
    else:
        v=assemble(*sys.argv[1:])
        print(json.dumps(v,indent=2))
