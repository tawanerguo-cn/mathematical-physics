"""Recover an independent fixed-order diagnostic from arXiv:2612.15376v1.
Figure readouts only. No resummation is used as the fixed-order term.
"""
import csv, math, hashlib, tarfile, json, sys
import numpy as np
from scipy.integrate import quad
from v7ref import P,R,F,integral,towers

data=R/'data/v7ref_nnlojet.csv'
def extract(archive):
    import fitz
    def panel(name,digest):
        with tarfile.open(archive) as t:
            b=t.extractfile('Figures/'+name+'.pdf').read()
        assert hashlib.sha256(b).hexdigest()==digest
        with fitz.open(stream=b,filetype='pdf') as doc:
            return doc[0].get_drawings()
    def steps(d,i,cv,x0,dx,limits):
        arr=np.full(100,np.nan)
        for _,u,v in d[i]['items']:
            if abs(u.x-v.x)<.01:continue
            x,y=(u.x-x0)/dx,(v.x-x0)/dx
            assert abs(x-round(x))<.005 and abs(y-round(y))<.005 and y>x
            assert abs(v.y-u.y)<1.e-5
            arr[round(x):round(y)]=cv(u.y)
        assert np.all(np.isfinite(arr[slice(*limits)]))
        return arr
    d=panel('summed-expansions','53671024d6a69e8e5a78cc12ba625a1ecb44fab0aa0af3fcf11bd702e6032527')
    cv=np.poly1d(np.polyfit([d[i]['rect'].y0 for i in range(3,10)],1+.05*np.arange(7),1))
    r=[steps(d,i,cv,39.602,3.6,(3,75)) for i in [13,12,11]]
    d=panel('matched-progressions-row-SCETsym','43bc9d6ae8658be7331ea8cc3f05880673114bd8f1473e94ea95ef93e3504802')
    cs=np.poly1d(np.polyfit([d[i]['rect'].y0 for i in range(3,9)],np.arange(6),1))
    # Figure 5 left panel, Eq. (5.9): CTTW remainder is switched off above .80.
    t=[steps(d,i,cs,11.970,1.971,(80,100)) for i in [17,20]]
    with data.open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['i','R_LO','R_NLO','R_NNLO','fixed_NLO','fixed_NNLO'])
        for i in range(3,75):wr.writerow([i,*[p[i] for p in r],'',''])
        for i in range(80,100):wr.writerow([i,'','','',*[p[i] for p in t]])

def lo_gt(c):
    """Exact three-body LO rate above Cpar=c as a smooth quadrature."""
    if c>=.75:return 0.
    assert 0<c<.75
    A=(3-c)/(6+c)
    B=math.sqrt(9-12*c)/(6+c)
    def fn(t):
        a=A+B*math.sin(t); q=1-a
        w=c*a*q/(6*a-c*q)
        delta=math.sqrt(max(q*q-4*w,0))
        h=(q+delta)/2
        return 4*B*math.cos(t)/(3*a)*((q*q+1)*math.log(h*h/w)-2*delta+q*delta/2)
    return quad(fn,-math.pi/2,math.pi/2,epsabs=1.e-11,epsrel=2.e-12)[0]

def build():
    d,_=towers()
    a=(.118/(2*np.pi))**np.arange(1,4)
    old=np.genfromtxt(R/'data/v7ref_cpar.csv',delimiter=',',names=True)['fig1606_weighted']
    rx=np.genfromtxt(data,delimiter=',',names=True)
    r=np.stack([rx[name][:72] for name in ('R_LO','R_NLO','R_NNLO')])
    assert np.all(rx['i']==np.r_[3:75,80:100]) and np.all(np.isfinite(r))
    lo=np.arange(3,75)/100
    hi=lo+.01; m=lo+.005
    # lp and atmid represent unweighted bin integrals of the LP density
    # and midpoint approximations, respectively.
    lp=np.array([P(t).integ()(np.log(6/lo))-P(t).integ()(np.log(6/hi)) for t in d])
    atmid=np.array([P(t)(np.log(6/m))/m*.01 for t in d])
    exact=-np.diff([lo_gt(j/100) for j in range(3,76)])
    def check_lo(t):
        dif=t[0]/r[0]/exact-1
        return dict(max=float(max(abs(dif))),median=np.median(abs(dif)),
           early_rms=np.mean(dif[:7]**2)**.5,first=t[0,0]/exact[0])
    def recover(t):
        s=np.cumsum(t*a[:,None],axis=0)/r
        return np.diff(s,axis=0,prepend=0)/a[:,None]
    def weighting(t,n):
        # Integrate the known LP term analytically. Apply midpoint weights
        # to the residual after preserving each unweighted bin integral.
        w=np.array([[integral(x,u,n)-integral(x,l,n)for l,u in zip(lo,hi)] for x in d])
        return (t-lp)*m**n+w
    t=recover(atmid); w=weighting(t,1); alt=weighting(recover(lp),1)
    # Conservative *readout sensitivity* only. Assumes .004 pt displacement
    # on both step curves. This does not cover unknown MC errors or biases.
    s=np.cumsum(atmid*a[:,None],axis=0)
    sensitivity=(.004/509.53)*(abs(s[2])/r[2]**2+abs(s[1])/r[1]**2)*m/a[2]
    h1=rx['fixed_NLO'][72:]; h2=rx['fixed_NNLO'][72:]
    tail=.01*np.array([0*h1,h1/a[1],(h2-h1)/a[2]])
    u=(np.arange(80,100)+.5)/100
    with (F/'v7ref_bins.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['C_lo','C_hi','A_integral','A_exact','B_integral','C_integral','Cpar_times_C_integral','alternate_ratio_model'])
        for j in range(72):
            wr.writerow([(j+3)/100,(j+4)/100,t[0,j],exact[j],t[1,j],t[2,j],w[2,j],alt[2,j]])
        for j in range(20):
            wr.writerow([(j+80)/100,(j+81)/100,0,0,tail[1,j],tail[2,j],tail[2,j]*u[j],''])
    obs=[]
    for k,j in [(4,10),(10,20),(20,40),(40,60),(60,74),(4,74),(80,100)]:
        oldv=sum(old[k//2:j//2])*.02
        if j<=74:
            sl=slice(k-3,j-3)
            new=w[2,sl].sum()
            avg=alt[2,sl].sum()
            plain=t[2,sl]@m[sl]
            sens=sensitivity[sl].sum()
        else:
            new=tail[2]@u
            avg=None;plain=new;sens=.01*.008*u.sum()/23.04/a[2]
        obs.append(dict(lo=k/100,hi=j/100,CoLoRFulNNLO=oldv,NNLOJET=new,difference=new-oldv,
                        bin_mean_numerator=avg,midpoint_weight=plain,readout_shift=sens))
    mixed=[]
    for k in [3,4,6,8,10,12,14]:
        small=integral(d[2],k/100)
        hard=w[2,k-3:71].sum()
        shoulder=old[37:40].sum()*.02
        high=tail[2]@u
        mixed.append(dict(cut=k/100,LP=small,NNLOJET=hard,CoLoRFulNNLO_shoulder=shoulder,NNLOJET_tail=high,
                           hybrid_diagnostic=small+hard+shoulder+high))
    assert check_lo(atmid)['early_rms']<.0004 and check_lo(lp)['early_rms']>.003
    assert abs(obs[-1]['difference'])<1 and abs(obs[-2]['difference']+192.6)<1
    return dict(source='arXiv:2612.15376v1 Figures 3,5 (CTTW C>=0.80 only)',
                first_ratio=r[0,0],LO_midpoint=check_lo(atmid),LO_integral=check_lo(lp),
                bulk=w.sum(1).tolist(),tail=(tail@u).tolist(),segments=obs,mixed=mixed)

if __name__=='__main__':
    if len(sys.argv)>1:
        if len(sys.argv)!=3 or sys.argv[1]!='--extract':raise ValueError('--extract path_to_arXiv_2612.15376v1.tar')
        extract(sys.argv[2])
    out=json.dumps(build(),indent=2,allow_nan=False)+'\n'
    (F/'v7ref_jet.json').write_text(out)
    print(out)
