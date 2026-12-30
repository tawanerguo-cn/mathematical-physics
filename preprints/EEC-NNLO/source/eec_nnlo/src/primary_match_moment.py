"""6 z (1-z) moment, CF^2 Tf nf, of D3 and the true exchange term."""
import json
from pathlib import Path
from scipy.special import roots_legendre
import numpy as np
from abrr_virt_check import transition
from amplitude_qqg_moments import calc,outer,numerical,ROOT
import exch,subprocess
def cat():
    d={}
    for ch in ['E20','E11','ER']:
        expr=outer(calc('zz',ch))
        val=numerical(expr,dps=44) if expr.free_symbols else expr.evalf(38)
        d[ch]=dict(expression=str(expr),value=float(val),precise=str(val))
        print(ch,val,flush=True)
    old=float(json.loads((ROOT/'results/amplitude_qqg_ns_weight.json').read_text())['E']['decimal'])
    assert abs(sum(i['value'] for i in d.values())-old)<1e-10
    return d
def correction(n,j=0):
    t,w=roots_legendre(n);t=(1+t)/2;w=w/2
    x=t*t*(3-2*t);w=w*6*t*(1-t)
    Y,V=np.meshgrid(x,x);Z=(1-Y)*V;S=(1-Y)*(1-V)
    T=Y/Z+Z/Y+2*S/(Y*Z)
    a=np.log(S);l=np.log(Y*Z)
    weight=3*Y*Z*S/((Y+Z)*(Y+S)*(Z+S))
    if j:
        weight=sum(1.5*i*(1-r)*r**j for i,r in [(Y,Y/((Y+Z)*(Y+S))),(Z,Z/((Y+Z)*(S+Z))),(S,S/((S+Y)*(S+Z)))])
    W=(1-Y)*np.outer(w,w)*T*weight
    fs=a*np.pi**2/6+146*a/27+8*l/3-7*np.pi**2/18+37*1.2020569031595943/9-5867/324
    return np.sum(W*(fs-transition(S,Y,Z)*l/3))
def xmoment(n,k,more=False):
    exch.build()
    t,w=roots_legendre(n);t=(1+t)/2;w=w/2
    z=t*t*(3-2*t)
    wt=w*6*t*(1-t)*6*z*(1-z)
    lines=subprocess.check_output([str(exch.BIN),str(k),'5'],input=''.join(f'{a:.18g}\n' for a in z),text=True)
    a=np.array([list(map(float,r.split())) for r in lines.splitlines()])
    if more:return [(wt*z**j)@a[:,3] for j in range(3)]
    return (wt@a[:,[1,3]]).tolist()
def run():
    d=cat()
    # C=3 sum s_ij(1-z_ij)=6 Y Z S / product
    corrections=[2*correction(i) for i in (96,180,288)]
    d3=-48*(d['E20']['value']+d['E11']['value'])+corrections[-1]
    data=dict(catani=d,corrections=corrections,D3=d3,exchange=[])
    print('D3',corrections,d3,flush=True)
    for n,k in [(24,14),(40,22),(64,30)]:
        val=xmoment(n,k)
        data['exchange'].append(dict(n=n,k=k,B=val[0],X=val[1]))
        print(n,k,val,flush=True)
        (ROOT/'results/primary_match_moment.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':run()
