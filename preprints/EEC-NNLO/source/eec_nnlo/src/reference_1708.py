"""CoLoRFulNNLO 1708.04093 Fig.1 fixed order, logarithmic plot only.
This is a low-precision graphic readout, not a reference table. No
resummation, matching, event data or scale bands enter the subtraction.
"""
import argparse,tarfile,hashlib,json
from pathlib import Path
import numpy as np
from mpmath import mp
from reference_fit import OUT,R1,R2,af_weighted
from reference_reduce import ROOT,write
import lo,nlo

ID='91464462c80abb46dd02a726867b0ab58adb5482a459657e230c88e379f82145'

def digitize(file):
    import fitz
    with tarfile.open(file,'r:*') as tar:
        b=tar.extractfile('FO_0p118.pdf').read()
    assert hashlib.sha256(b).hexdigest()==ID
    with fitz.open(stream=b,filetype='pdf') as pdf:
        d=pdf[0].get_drawings()
    assert len(d)==1128
    ticks=[p['rect'].y0 for p in d[14:20]]
    to_log=np.poly1d(np.polyfit(ticks,np.log([.05,.1,.2,.5,1,2]),1))
    x0,x1=d[57]['rect'].x0,d[57]['rect'].x1
    def series(path,ratio=False):
        a=np.full(100,np.nan)
        for tag,u,v in path['items']:
            if abs(u.y-v.y)>.0001: continue
            assert tag=='l'
            l,r=sorted((100*(x1-u.x)/(x1-x0),100*(x1-v.x)/(x1-x0)))
            assert abs(l-round(l))<.002 and abs(r-round(r))<.002
            a[round(l):round(r)]=1+(321.4422-u.y)/119.055 if ratio else np.exp(to_log(u.y))
        return a
    L,N,T=[series(p) for p in d[79:82]]
    ratio=series(d[677],True)
    return L,N,T,ratio

def theory(z0,z1,order=8):
    x,w=np.polynomial.legendre.leggauss(order)
    out=[]
    with mp.workdps(21):
        for l,r in zip(z0,z1):
            row=[]
            for a,b in zip(x,w):
                z=(l+r)/2+a*(r-l)/2
                A=float(lo.A(z))
                B=float(nlo.B(z))
                fit=af_weighted(z)/(2*z*(1-z)) if l>=.01 and r<=.98 else np.nan
                row.append(np.array([A,B,8*fit+R1*B+(R2-R1**2)*A])*(b/2))
            out.append(np.sum(row,axis=0))
    return np.array(out).T

def execute(file):
    L,N,T,ratio=digitize(file)
    i=np.flatnonzero(np.isfinite(N*T))
    a=.118/(2*np.pi)
    delta=np.pi/100
    z0,z1=np.sin(i*delta/2)**2,np.sin((i+1)*delta/2)**2
    scale=delta/(z1-z0)
    av,bv,fit=theory(z0,z1)
    AL=scale*L[i]/a
    BN=scale*(N[i]-L[i])/a**2+R1*AL
    barC=scale*(T[i]-N[i])/a**3
    C=barC+R1*BN+(R2-R1**2)*AL
    # Keep a second conversion with analytical lower orders to use one
    # more bin when the LO central curve is clipped out of the frame.
    C_alt=barC+R1*bv+(R2-R1**2)*av
    check=scale*T[i]*(1-ratio[i])/a**3-barC
    # Sensitivity to a 0.005pt independent readout displacement on
    # both high-order curves, not a bound on MC or systematic errors.
    sensitivity=scale*(T[i]+N[i])/a**3*.005/58.85
    cols=dict(z_lo=z0,z_hi=z1,chi_deg_lo=180-(i+1)*1.8,chi_deg_hi=180-i*1.8,
              curve_LO=L[i],curve_NLO=N[i],curve_NNLO=T[i],
              A_Fig1=AL,A_analytic=av,B_Fig1=BN,B_analytic=bv,
              Cbar_Fig1=barC,C_Fig1=C,C_Fig1_using_known_lower_orders=C_alt,
              C_AF_fit=fit,Cbar_ratio_minus_top=check,Cbar_readout_sensitivity=sensitivity)
    write(cols,'1708_digitized')
    meta=dict(source='https://arxiv.org/src/1708.04093',figure_sha256=ID,
          description='Low precision digitization only, not exact data. No MC statistical error bars given. Curves in 1/radian, coefficients averaged over the corresponding z bins. Charge decomposition unavailable.',
          count_Cbar=len(i),count_C=int(np.sum(np.isfinite(C))),
          max_relative_ratio_check=float(np.nanmax(abs(ratio[i]-N[i]/T[i]))),
          median_relative_A_error=float(np.nanmedian(abs(AL/av-1))),
          median_relative_B_error=float(np.nanmedian(abs(BN/bv-1))),
          median_relative_C_AF_diff=float(np.nanmedian(abs(C/fit-1))))
    print(meta)
    with (OUT/'reference_1708_digitized.json').open('w') as out:json.dump(meta,out,indent=2)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('archive',type=Path,nargs='?',default=ROOT/'refs'/'reference'/'1708.04093.tar.gz')
    execute(p.parse_args().archive)
