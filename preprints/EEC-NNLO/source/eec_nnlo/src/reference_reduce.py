"""Read additive EERAD3 v2 bin integrals, convert to 2z(1-z) EEC averages.
Measurements are separate Monte Carlos per multiplicity. Raw error estimates
are statistical, conditional on the EERAD3 technical cut and phase mapping.
"""
import argparse
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'data'/'reference_eerad'
OUT=ROOT/'results'
# Stripping CF=4/3, TF=1/2, nf=5. Keep colour in LO.
SERIES={
  'ns_pilot':('Cns',1,{'VV':2201,'RV':2202,'RR':2204}),
  'lo':('A',1,{'LO':1200}),
  'nf':('Bf',10/3,{'V':1201,'R':1252}),
  'nf2_y8':('Cff',25/3,{'VV':1202,'RV':1251}),
  'nf2':('Cff',25/3,{'VV':1610,'RV':1510})}

def read_hist(directory,seed,ch,mode):
    name=f'Zqq.3j.{seed:04d}.{ch}.*.{mode}.dat'
    path,=directory.glob(name)
    arr=np.loadtxt(path)
    nbins=50 if mode=='eec' else 5
    assert arr.shape==(nbins,5) and np.all(np.isfinite(arr))
    step=1/50 if mode=='eec' else 1
    np.testing.assert_allclose(arr[:,0],step*np.arange(nbins),rtol=1e-12)
    np.testing.assert_allclose(arr[:,1],step*(1+np.arange(nbins)),rtol=1e-12)
    assert np.all(arr[:,3]>0)
    return arr[:,2:4]

def reduce(order,mode,directory=None,channels=None):
    name,strip,default=SERIES[order]
    def subdir(ch,seed):
        if directory is not None: return directory
        if order=='ns_pilot': return RAW/'exploratory'/'results'
        return RAW/('cut' if ch in ('RV','VV') and seed>=1500 else 'run')/'results'
    if channels is None: channels=default
    bins=mode=='eec'
    lbl='_avg' if bins else '_moment'
    ib=np.arange(50 if bins else 5)
    output={'z_lo':ib/50,'z_hi':(ib+1)/50,'z_mid':(ib+.5)/50} if bins else {'k':ib}
    obs={ch:read_hist(subdir(ch,seed),seed,ch,mode)/strip*(50 if bins else 1) for ch,seed in channels.items()}
    output[name+lbl]=sum(v[:,0] for v in obs.values())
    output[name+'_err']=np.sqrt(sum(v[:,1]**2 for v in obs.values()))
    for ch,v in obs.items():
        if len(channels)>1:
            output[ch+lbl]=v[:,0]
            output[ch+'_err']=v[:,1]
    return output

def write(d,name):
    path=OUT/f'reference_{name}.csv'
    np.savetxt(path,np.column_stack(list(d.values())),header=','.join(d),comments='',delimiter=',',fmt='%.14g')
    print(path.name)

def validate(order):
    """Separate checks on binned A or the colour CF TF nf of B.
    Gauss-Legendre on each bin. Quartic domain variables at physical ends.
    """
    from mpmath import mp
    try: from . import lo,nlo
    except ImportError: import lo,nlo
    func={'lo':lo.A,'nf':nlo.nf}[order]
    def gl(n):
        x,w=(v.flatten() for v in np.polynomial.legendre.leggauss(n))
        exact=[]
        for i in range(50):
            integral=mp.zero
            for xi,wi in zip(x,w):
                t=(mp.mpf(float(xi))+1)/2
                jac=4*t**3 if i in (0,49) else 1
                z=t**4/50 if i==0 else (1-t**4/50 if i==49 else (i+t)/50)
                integral+=float(wi)*jac*z*(1-z)*func(z)
            exact.append(float(integral))
        return np.array(exact)
    with mp.workdps(27):
        approx,exact=gl(12),gl(22)
    vals=reduce(order,'eec')
    val=SERIES[order][0]
    err=vals[val+'_err']
    residual=vals[val+'_avg']-exact
    vals.update(analytic_avg=exact,quadrature_change=np.abs(approx-exact),
                MC_minus_analytic=residual,abs_difference=np.abs(residual),pull=residual/err)
    write(vals,order+'_comparison')
    print('max quadrature change',np.max(np.abs(approx-exact)),
          'max abs pull',np.max(np.abs(residual/err)),
          'max abs pull (omit endpoint bins)',np.max(np.abs(residual/err)[1:-1]))
    return vals

def export(order):
    name=SERIES[order][0]
    b,m=reduce(order,'eec'),reduce(order,'moms')
    write(b,order+'_bins')
    write(m,order+'_moments')
    np.testing.assert_allclose(np.mean(b[name+'_avg']),m[name+'_moment'][0],rtol=1e-8)
    print('k0',m[name+'_moment'][0],'+-',m[name+'_err'][0])

def cut_scan():
    """Independent RV and VV jobs. The second 1e-8 RV is the baseline code."""
    runs=[(ii,1500+ii,1600+ii if ii!=8 else 1202) for ii in range(6,11)]
    runs.append((8,1251,1202))
    rows=[]
    for power,rv,vv in runs:
        channels={'VV':vv,'RV':rv}
        b=reduce('nf2','eec',channels=channels)
        m=reduce('nf2','moms',channels=channels)
        k0,err=m['Cff_moment'][0],m['Cff_err'][0]
        np.testing.assert_allclose(np.mean(b['Cff_avg']),k0,rtol=1e-8)
        rows.append((10.0**-power,vv,rv,k0,err,25*k0,25*err,b['Cff_avg'][0],b['Cff_err'][0],
                     b['Cff_avg'][-1],b['Cff_err'][-1]))
    write(dict(zip(('y0','seed_VV','seed_RV','Cff_k0','err_k0','Cpar_nf2',
                    'err_Cpar','first_bin','err_first','last_bin','err_last'),
                    np.array(rows).T)),'nf2_cut')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('orders',nargs='*',default=list(SERIES))
    parser.add_argument('--validate',action='store_true')
    args=parser.parse_args()
    for order in args.orders:
        export(order)
        if order=='nf2': cut_scan()
        if args.validate and order in ('lo','nf'):
            validate(order)
