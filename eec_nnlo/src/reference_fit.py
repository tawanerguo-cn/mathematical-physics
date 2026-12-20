"""Diagnostics only. Compare digitization with AF arXiv:2403.04077 Eq. (70).
Do not treat a fit or figure as an exact fixed-order coefficient.
"""
import numpy as np
import json
from mpmath import mp
import endpoints,lo,nlo
from reference_reduce import OUT,write

COL=endpoints.color_subs(3,5,0)
D=np.array([float(v.subs(COL))/8 for v in endpoints.coefficients(normalized_total=True)['back']])
R1,R2=(float(endpoints.total(i).subs(COL)) for i in (1,2))

def af_weighted(z):
    """z-bin integrand corresponding to sigma_tot, alpha_s/pi."""
    if not .01<=z<=.98:
        raise ValueError("outside quoted fit interval")
    y=1-z
    finite=np.polyval([15,130,408,544,308,226],np.log(y))+np.polyval([.70545,-15.494,39.568],np.log(z))/z
    return 2*z*(np.polyval(D[::-1],np.log(y))+y*finite)

def averages(order=12):
    x,w=np.polynomial.legendre.leggauss(order)
    groups=[]
    with mp.workdps(20):
        for i in range(50):
            vals=[]
            for xi,wi in zip(x,w):
                t=(mp.mpf(float(xi))+1)/2
                jac=4*t**3 if i in (0,49) else 1
                z=t**4/50 if i==0 else (1-t**4/50 if i==49 else (i+t)/50)
                weight=float(2*z*(1-z))
                vals.append(np.array([weight*float(lo.A(z)),weight*float(nlo.B(z)),
                   8*af_weighted(float(z)) if 0<i<49 else np.nan])*float(jac)*wi/2)
            groups.append(np.sum(vals,axis=0))
    return np.array(groups).T

def main():
    aa,bb,cbar=averages()
    cc=cbar+R1*bb-(R1**2-R2)*aa
    d=np.genfromtxt(OUT/'reference_1603_digitized.csv',delimiter=',',names=True)
    with (OUT/'reference_1603_digitized.json').open() as f:
        meta=json.load(f)
    b4=(d['Fig4_NLO']-d['Fig4_LO'])/((.118/(2*np.pi))**2*meta['median_Fig4_LO_over_expected'])
    w=d['Fig6_weighted_C']
    cols={key:d[key] for key in ['z_lo','z_hi','z_mid']}
    cols.update(B_born=bb,B_total=bb-R1*aa,B_from_Fig4=b4,
                C_total_AF_fit=cbar,C_born_AF_fit=cc,C_from_Fig6=w,
                C_Fig6_minus_AF_born=w-cc,C_Fig6_minus_AF_total=w-cbar)
    write(cols,'2403_fit_diagnostic')
    print('r1,r2,d (AF)',R1,R2,D)
    print('B from Fig4 vs Born, total mean abs difference',np.nanmean(abs(b4-bb)),np.nanmean(abs(b4-bb+R1*aa)))
    print('C from Fig6 vs Born, total mean abs difference',np.nanmean(abs(w-cc)),np.nanmean(abs(w-cbar)))
    print('C parameter B Born',3*np.mean(bb))

if __name__=='__main__':
    main()
