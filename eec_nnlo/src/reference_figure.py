"""Digitize arXiv:1603.08927 Figs. 4 and 6, do not use as exact NNLO data."""
import argparse,hashlib,json,tarfile
from pathlib import Path
import numpy as np
from reference_reduce import ROOT,OUT,write

SOURCE='https://arxiv.org/src/1603.08927'
SHA={
 'eec-Ccoeff.pdf':'eef1bf239fec00e078fde4ee43a5607ca715b6acca76e07313e68ad838a31d05',
 'eec-physical.pdf':'2503f8f01f40fa0133497ec0a5257e66faf52764e894c1174f54046b84940c26'}

def paths(file):
    import fitz
    drawings=[]
    with tarfile.open(file,'r:*') as tar:
        for name,digest in SHA.items():
            b=tar.extractfile(name).read()
            assert hashlib.sha256(b).hexdigest()==digest
            with fitz.open(stream=b,filetype='pdf') as pdf:
                drawings.append(pdf[0].get_drawings())
    return drawings

def digitize(file):
    d,f=paths(file)
    assert (len(d),len(f))==(261,353)
    x0=d[11]['rect'].x0
    x1=d[23]['rect'].x0
    ytick=[d[11]['rect'].y1]+[p['rect'].y0 for p in d[6:11]]+[d[11]['rect'].y0]
    y=np.poly1d(np.polyfit(ytick,np.arange(-4000,2500,1000),1))
    t=np.arange(50)
    w=np.full(50,np.nan)
    err=w.copy()
    for i in range(49):
        p=d[64]['items'][2*i]
        assert abs((p[1].x-x0)/(x1-x0)*50-i)<.001
        assert abs((p[2].x-x0)/(x1-x0)*50-i-1)<.001
        mid=y(p[1].y)
        hi=y(d[65+2*i]['items'][0][2].y)
        lo=y(d[163+2*i]['items'][0][2].y)
        assert hi>mid>lo and abs(mid-(hi+lo)/2)<.2
        w[49-i]=mid
        err[49-i]=(hi-lo)/2
    r=f[19]['rect']
    def series(path):
        a=np.full(50,np.nan)
        for v in [p[1] for p in path['items']]+[path['items'][-1][2]]:
            i=(v.x-r.x0)/(x1-x0)*50-.5
            assert abs(i-round(i))<.001
            a[49-round(i)]=(r.y1-v.y)*.2/(r.y1-r.y0)
        return a
    lo,nlo,nnlo=map(series,f[83:86])
    a=.118/(2*np.pi)
    check=np.genfromtxt(OUT/'reference_lo_comparison.csv',delimiter=',',names=True)
    k0=lo/(a*check['analytic_avg'])
    k2=(nnlo-nlo)/(a**3*w)
    k=np.nanmedian(k0)
    inferred=(nnlo-nlo)/a**3/k
    write(dict(z_lo=t/50,z_hi=(t+1)/50,z_mid=(t+.5)/50,
               Fig6_weighted_C=np.round(w,1),Fig6_error_bar=np.round(err,1),
               Fig4_LO=np.round(lo,6),Fig4_NLO=np.round(nlo,6),Fig4_NNLO=np.round(nnlo,6),
               Fig4_diff_rescaled=np.round(inferred,1)),'1603_digitized')
    meta=dict(source=SOURCE,figures_sha256=SHA,
              description='Low-precision figure readout only. 2 z(1-z) C(z) inferred from axes and LO. Pure coefficient in Fig6, first z bin clipped. Original charge content unverified.',
              Fig4_nominal_alpha_s=.118,
              median_Fig4_LO_over_expected=float(k),range_Fig4_LO_over_expected=[np.nanmin(k0),np.nanmax(k0)],
              median_Fig4_NNLO_minus_NLO_over_a3_Fig6=np.nanmedian(k2),
              max_abs_Fig4_difference_rescaled_minus_Fig6=np.nanmax(np.abs(inferred-w)),
              indicative_C_parameter_coefficient_with_first_bin_from_Fig4=float(3*(np.nansum(w)+inferred[0])/50))
    with (OUT/'reference_1603_digitized.json').open('w') as out:
        json.dump(meta,out,indent=2)
    print(meta)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('archive',type=Path,nargs='?',default=ROOT/'refs'/'reference_1603.08927.tar.gz')
    digitize(p.parse_args().archive)
