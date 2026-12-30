"""Whole open-angle FFf component, deterministic finite integration.

This is not the six-colour sum and does not include z=0,1. Grid
variations are diagnostics and are not rigorous error bounds.
"""
from v20ab_full import *
from v20ab_rest import ss
from series3 import fields
from primary_h import projected
import nlo_ss

def virtual(z,u,n,quick=False):
    a,w=gauss(n*2)
    t=(1-u)*a
    r=1-u/(1-t)
    den=1-z*t
    y=(1-u-t)/den
    V=projected(t,r,z,None,None,False)[:,1]
    hpp=float((w*(1-u)*(t*y)**2/(2*den))@V)
    hps=ps(z,u,n,None,1,'float' if quick else True)
    return hpp,hps
def closure(z,level=0,order=18,ss_order=10,quadPP=False,L=0,quick=False):
    if not 0<z<1:raise ValueError('open angle required')
    d=fields(z,15)
    pol=np.array(d['soft_mass_poly'],float)*2/3
    h0=float(d['H0'])*2/3
    b,p=bind(False),bind(quadPP,True)
    ns=14+5*level
    rows=[]
    for x,w in zip(*gauss(order)):
        u=x*x
        hpp,hps=virtual(z,u,ns+int(-np.log(u)*1.3),quick)
        a=node(z,-2*np.log(x),level,b,p)
        a['Hpp']=hpp
        a['Hps']=hps
        a['w']=2*w/x
        a['h_integrand']=hpp+hps-h0
        a['r_integrand']=a['total']-np.polynomial.polynomial.polyval(-a['t'],pol)
        rows.append(a)
    R=sum(k['r_integrand']*k['w'] for k in rows)+exact_offset(z)
    H=sum(k['h_integrand']*k['w'] for k in rows)
    rrss,hss,ss_v2=ss(z,ss_order,b)
    scale=L*float(d['scale_slope'])
    local=float(d['base'])
    total=R+H+rrss+hss+local+scale
    return dict(z=z,level=level,order=order,ss_order=ss_order,quick_H=quick,
          log_mu2_over_Q2=L,scale_contribution=scale,base=local,R=R,H=H,RR_SS=rrss,H_SS=hss,
          FFf=total,colour_weighted_Nc3_nf5=total*40/9,C_total=None,nodes=rows)
if __name__=='__main__':
    z=float(sys.argv[1])
    level,order,s=map(int,sys.argv[2:5])
    quick='--quick' in sys.argv
    d=closure(z,level,order,s,'--quadPP' in sys.argv,quick=quick)
    print({k:v for k,v in d.items() if k!='nodes'},flush=True)
    dest=ROOT/'results'/(f'v20ab_point_{z}_L{level}_{order}_{s}'+('_quick' if quick else '')+
                         ('_quadPP' if '--quadPP' in sys.argv else '')+'.json')
    dest.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n',encoding='utf-8')
