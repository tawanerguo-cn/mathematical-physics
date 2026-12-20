"""Rational arithmetic certificate for the five-particle radial deformation."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from fractions import Fraction as F
from itertools import combinations
from hashlib import sha256
from v20input import getlines,results
from collections import Counter
import json
W=F(7,50);R=F(7,20);T=F(9,20);P=F(1,5)
Z=F(1,1000)
def verify():
    # D^2=1+d^2, d=mu*beta*t, with mu<=1/2 and mu*beta<=1/4.
    d=T/4;D=1-d*d;s=R/2
    xi=W/R;nu=R/T;k=T*xi
    bounds={}
    def positive(label,y):
        assert y>0,(label,y)
        bounds[label]=str(y)
    positive('hard_slope_margin',1-(1+1/T**2)*xi**2)
    positive('hard_pair_margin',1-xi)
    positive('soft_slope_margin',1-(1+T**2)*xi**2)
    positive('hard_internal_margin',(1-W)**2-(R+W)**2)
    positive('hard_mass02_03',1-R*R)
    positive('hard_mass23',(1-R)**2)
    positive('small_soft_mass23',(1-nu)**2)
    positive('soft_internal_margin',(1-W)**2-(s+d*W)**2-(R+T)**2)
    positive('soft_internal_0ij',1-s*s-(R+T)**2)
    positive('soft_small_ratio',1-2*T*xi-(1+T*T)*xi**2)
    positive('soft_large_ratio',1-T-T*T)
    positive('soft_middle_ratio',1-2*k-k*k)
    positive('soft_pair_ratio',1-k)
    # Uniform bounds on all external masses and the angular map.
    small=F(21,100)
    large=F(203,100)
    b1=F(246,100)
    err=F(17,100)
    positive('W_inflation',F(3,20)**2-(1+d*d)*W**2)
    positive('B0_margin',large-(2+F(3,20)**2))
    positive('B1_margin',b1-(F(99,70)+F(3,20))**2)
    assert F(99,70)**2>2
    positive('soft_B1',b1-W**2-(1+W)**2-(s+d*W)**2)
    positive('external_relative_loss',err-(s+T/2*F(41,40))**2)
    assert F(41,40)**2>=1+W**2
    positive('external_loss_no_hard',err-(s+T*W)**2)
    positive('external_Q_margin',1-T**2-W**2-err)
    positive('external_Q_complex_radius',1-T**2-P*(1+W**2+err))
    positive('soft_Q_mod',large-(1+W**2+err)/D)
    positive('soft_Q_real',small-W**2-err-d*d*(1+W**2+err)/D)
    positive('hard_Q_real',small-R**2-W**2)
    positive('complex_rho_margin',1-P*b1)
    def optical(t):return t/((1+large*t)*(1+b1*t))
    radii={
      'complex_rho': D*W**2*(1-P*large)*optical(P),
      'real_rho': D*W**2*(1-small)*min(optical(P),optical(1)),
      'outer_lambda':W**2/(15+14*W**2),
      'outer_hard':W**2*min(optical(P),optical(1))}
    for tag,r in radii.items():positive(tag+'_margin',r-Z)
    return dict(W=str(W),R=str(R),T=str(T),rho_squared=str(P),proved=str(Z),
                radii={k:str(t)for k,t in radii.items()},
                decimals={k:float(t)for k,t in radii.items()},slack=bounds)
def inputs():
    groups=0;tn=Counter();masks=set();rows=0
    for E,L in getlines('RR'):
        masks.update(E);groups+=1;rows+=len(L)
        for c,b,U,p,q in L:
            U=tuple(map(int,U))
            assert len(U)==10 and min(U)>=0 and b>=0 and q
            assert len(E)-sum(U)==2
            tn[c]+=1
    assert groups==630 and rows==1128099
    assert masks<={e for e in range(32)if 2<=e.bit_count()<=4} and {e.bit_count()for e in masks}=={2,3,4}
    return dict(groups=groups,rows=rows,masks=sorted(masks),colour_counts=dict(tn),
                source_sha256=sha256((results/'v20_RR.jsonl.gz').read_bytes()).hexdigest())
if __name__=='__main__':
    q=verify();print(q['decimals'],flush=True)
    q.update(inputs())
    (results/'v20rad_RR.json').write_text(json.dumps(q,indent=1)+'\n',encoding='utf8')

