"""Born-normalized CF^2 T_F n_f coefficients at mu=Q. Smooth weights and nine numerical estimates."""
import numpy as np
import math,json,csv
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def polynomial(coeffs,*,color=None):
    """Weight 6 z(1-z) times a polynomial (ascending powers, degree <=8).
    Uncolored by default. Pass color=(Nc,nf) to multiply by CF^2 Tf nf.
    Error is replicate standard error, not an error bound. Low orders use
    the higher-statistics, separately sampled three-moment table.
    """
    c=np.asarray(coeffs,dtype=float)
    if c.ndim!=1 or len(c)<1 or len(c)>9 or not np.isfinite(c).all():
        raise ValueError('give 1 to 9 finite real power coefficients')
    if len(c)<=3:
        c=np.pad(c,(0,3-len(c)))
        tab=np.genfromtxt(ROOT/'results/EEC_CF2Tnf_moments.csv',delimiter=',',names=True)
        x=tab['CF2Tnf_estimate']
        cov=np.array(json.loads((ROOT/'results/primary_cov.json').read_text())['cov'])
        data='moments'
    else:
        c=np.array([sum(c[j]*math.comb(i,j)/math.comb(8,j) for j in range(min(i+1,len(c))))/9 for i in range(9)])
        tab=np.genfromtxt(ROOT/'results/EEC_CF2Tnf_probes.csv',delimiter=',',names=True)
        x=tab['CF2Tnf_probe']
        cov=np.array(json.loads((ROOT/'results/primary_beta_cov.json').read_text())['covariance'])
        data='Bernstein'
    fac=1
    if color is not None:
        n,nf=color
        if int(n)!=n or int(nf)!=nf or n<2 or nf<1:raise ValueError('physical integer Nc,nf required')
        fac=((n*n-1)/(2*n))**2*nf/2
    return dict(mean=float(fac*c@x),mc_se=float(abs(fac)*np.sqrt(c@cov@c)),channel='CF^2 TF nf',weighted=color is not None,source=data)
def residual_required(z):
    """Legacy decomposition excluding R. For the estimate with R, use point()."""
    with (ROOT/'results/EEC_CF2Tnf_decomposition.csv').open() as f:
        rows={float(r['z']):r for r in csv.DictReader(f)}
    z=float(z)
    if z not in rows:raise NotImplementedError('only the nine published decompositions are tabulated')
    r=rows[z]
    return dict(z=z,subtotal=float(r['subtotal_before_residual']),mc_se=float(r['subtotal_se']),
                required='integral b du/u [F(u,z)-F0(z)]',channel='CF^2 TF nf',total=None)
def point(z,*,color=None,mirror=False):
    """Stripped fixed-angle numerical estimate including R. No interpolation."""
    with (ROOT/'results/EEC_CF2Tnf_points.csv').open() as f:
        rows={float(t['z']):t for t in csv.DictReader(f)}
    z=float(z)
    if z not in rows:raise NotImplementedError('only the nine direct estimates are tabulated')
    factor=1.
    if color is not None:
        n,nf=color
        if int(n)!=n or int(nf)!=nf or n<2 or nf<1:raise ValueError('physical integer Nc,nf required')
        factor=((n*n-1)/(2*n))**2*nf/2
    t=rows[z]
    if mirror and not t['mirror_estimate']:raise NotImplementedError('only three paired samples')
    return dict(z=z,mean=factor*float(t['mirror_estimate' if mirror else 'CF2Tnf_estimate']),
                mc_se=factor*float(t['mirror_mc_se' if mirror else 'mc_se']),mirror=mirror,
                channel='CF^2 TF nf',weighted=color is not None,method='numerical, statistical SE only',C_total=None)
if __name__=='__main__':
    print(polynomial([1]))
    print(polynomial([1],color=(3,5)))
    print(residual_required(.5))
    print(point(.5))
