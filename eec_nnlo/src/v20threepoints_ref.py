"""Independent comparison with archived EEC graphic readings and the AF fit.
Only the references are reconstructed here. No value is written back to any cut.
"""
import csv,json
from functools import lru_cache
from math import log,pi,fsum,isclose
import numpy as np
from mpmath import mp
import lo,nlo,endpoints
import reference_fit as af
from v20threepoints import RES,lower,check,read
from hashlib import sha256

def fit(z):
    """Total-normalized, a_s=alpha_s/(2*pi), dz. Compare direct and weighted forms."""
    if not .01<=z<=.98:raise ValueError('AF interval')
    y=1-z;l,h=log(z),log(y)
    finite=226+308*h+544*h*h+408*h**3+130*h**4+15*h**5+(39.568-15.494*l+.70545*l*l)/z
    t=fsum(v*h**j/y for j,v in enumerate(back_total()))
    val=t+8*finite
    check(val,8*af.af_weighted(z)/(2*z*y))
    return val
@lru_cache(None)
def coeff(total=False):
    col=endpoints.color_subs(3,5,0)
    c=endpoints.coefficients(3,normalized_total=total)
    return {side:[float(v.subs(col))for v in c[side]] for side in ('small','back')}
def back_total():return coeff(True)['back']
def lp(z,total=False):
    v=coeff(total)
    return fsum(a*log(y)**j/y for s,y in [('small',z),('back',1-z)]for j,a in enumerate(v[s]))
def w(z):return 2*z*(1-z)
def weights(l,r,n):
    q,a=np.polynomial.legendre.leggauss(n)
    return [((l+r+(r-l)*float(u))/2,float(v)/2)for u,v in zip(q,a)]
def average(l,r,f,n=12):return fsum(a*f(z)for z,a in weights(l,r,n))
@lru_cache(None)
def bin_theory(l,r):
    with mp.workdps(23):
        x=weights(l,r,10)
        a=fsum(h*float(lo.A(y))for y,h in x)
        b=fsum(h*float(nlo.B(y))for y,h in x)
        d=af.R1*b+(af.R2-af.R1**2)*a
        return a,b,d,average(l,r,fit)+d
def locate(z,id,files):
    p=RES/('reference_'+id+'_digitized.csv')
    files[p.name]=sha256(p.read_bytes()).hexdigest()
    rows=[]
    for raw in csv.DictReader(p.read_text(encoding='utf8').splitlines()):
        t={k:float(a)if a else float('nan')for k,a in raw.items()}
        if t['z_lo']<=z<=t['z_hi']:rows.append(t)
    assert len(rows)==(2 if z==.5 else 1)
    return rows
def latest(z,files):
    """Recompute the published fixed-order curve difference in its own bin."""
    rows=[]
    for r in locate(z,'1708',files):
        l,h=r['z_lo'],r['z_hi']
        width=(r['chi_deg_hi']-r['chi_deg_lo'])*pi/180
        a=.118/(2*pi)
        A,B,d,af_bin=bin_theory(l,h)
        total=width*(r['curve_NNLO']-r['curve_NLO'])/((h-l)*a**3)
        born=total+d
        for t,s in ((A,'A_analytic'),(B,'B_analytic'),(total,'Cbar_Fig1'),
                    (born,'C_Fig1_using_known_lower_orders'),(af_bin,'C_AF_fit')):
            assert isclose(t,r[s],rel_tol=3e-10,abs_tol=1e-8),(t,r[s])
        # v7 model: hold the residual relative to the two leading-power towers
        # fixed within the bin. Also record flat and logit-density alternatives.
        delta=lp(z)-average(l,h,lp)
        row=dict(z_lo=l,z_hi=h,A_bin=A,B_bin=B,Born_minus_total_bin=d,AF_Born_bin=af_bin,
                 C_total_bin=total,C_Born_bin=born,C_Born_bin_digitized_lower=r['C_Fig1'],
                 readout_sensitivity=r['Cbar_readout_sensitivity'],LP_minus_bin=delta,
                 Born_flat=born,Born_logit=born*(h-l)/(log(h*(1-l)/(l*(1-h)))*z*(1-z)),
                 Born_v7=born+delta)
        rows.append(row)
    return rows
def early(z,files):
    rows=[]
    for r in locate(z,'1603',files):
        l,h=r['z_lo'],r['z_hi']
        t=r['Fig6_weighted_C']
        # Here the original plot is weighted. Reconstruct that density first.
        def reconstruct(total):
            g=lambda x:w(x)*lp(x,total)
            return (t+g(z)-average(l,h,g))/w(z)
        rows.append(dict(z_lo=l,z_hi=h,weight_bin=t,figure_bar=r['Fig6_error_bar'],
            flat=t/w(z),Born_if_Born=reconstruct(False),
            Born_if_total=reconstruct(True)+lower(z)['Born_minus_total']))
    return rows
def compare(row,files):
    z=row['z']
    d=lower(z)
    check(d['R1'],af.R1);check(d['R2'],af.R2)
    bar=fit(z);born=bar+d['Born_minus_total']
    new=latest(z,files);old=early(z,files)
    def mean(rows,k):return fsum(r[k]for r in rows)/len(rows)
    def diff(val):
        return dict(Born=val,total=val-d['Born_minus_total'],
            NS_minus_ref=row['Born']['non_singlet']-val,EM_minus_ref=row['Born']['EM']-val)
    return dict(AF=diff(born),Fig1708_v7=diff(mean(new,'Born_v7')),Fig1708_flat=diff(mean(new,'Born_flat')),
           Fig1708_logit=diff(mean(new,'Born_logit')),Fig1708_bins=new,
           Fig1603_if_Born=diff(mean(old,'Born_if_Born')),Fig1603_if_total=diff(mean(old,'Born_if_total')),
           Fig1603_bins=old)
def sources(files):
    meta={id:read('reference_'+id+'_digitized.json',files)for id in ('1603','1708')}
    meta.update(scope='AF eq.70 and EEC readings only. v7ref_bins.csv gives C-parameter bins, not angle bins. Cbar=total normalization. Point proxies from fixed bin residuals are conditional. Charge content not established.',
        v7_reconstruction='C_Born(bin) + P(z) - <P>bin, P=LP_small+LP_back. Average both one-sided proxies at a common boundary and preserve both readings.',
        references=['https://arxiv.org/abs/2403.04077','https://arxiv.org/abs/1708.04093v2','https://arxiv.org/abs/1603.08927v1'])
    return meta
