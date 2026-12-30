"""Non-singlet FAf, Born a^3 dz, ordered delta->0 then nu->0.

P,T denote residues in the secondary mass Mellin exponent. Regulator
on PS real and PS soft only: s_(qbar,g)^delta, with q measured.
"""
from pathlib import Path
import numpy as np
from functools import lru_cache
import json
ROOT=Path(__file__).resolve().parents[1]
def read(name):return json.loads((ROOT/'results'/(name+'.json')).read_text(encoding='utf-8'))
def getrow(z):
    key=str(float(z))
    a=read('v20na_residue')
    for u,p in a.items():
        if float(u)==float(z):return p
    from v20na_residue import summary
    p=summary(key)
    if p['H3']is None:
        import v20hard
        p['H3']=float(v20hard.evaluate(key)[4])
    return p
def matrix(row,kind):
    d=np.zeros((2,4));r=np.asarray(row,float)
    if kind=='PG':d[1]=r[-4:]
    elif kind=='PS':d[:,1:]=r
    elif kind=='PP':d[:]=r[:,-4:]
    elif kind in ['GS','SS']:
        d[1,3]=r[-1]
        d[(1,2) if kind=='GS'else (0,3)]=r[-2]
    else:raise ValueError(kind)
    return d
def assemble(z,H4,real,soft):
    p=getrow(z)
    X=read('v20natri')['decimal']
    tau=np.array([float(X[str(i)])for i in (-1,0,1)])
    L=np.array(p['hard_tree'])
    T2=np.convolve(tau,L)[2]/2
    A=np.array(p['nu_poles_R_minus_S_minus_D'])
    P=p['P_minus_A']
    H3=p['H3']
    D=np.zeros((2,4));D[1]=p['D']
    R=np.sum(list(real.values()),axis=0)
    S=np.sum(list(soft.values()),axis=0)
    G=R-S-D
    H5=G[1,3]+P+T2

    diff=G[1,:3]-A
    control=[]
    for l in [0.,-2.,-4.,-6.,-8.]:
        correction=-l*diff[2]+l*l*diff[1]/2-l**3*diff[0]/6
        control.append([l,H3+H4+H5+float(correction)])
    out=dict(z=z,normalization='Born a^3 dz. FAf stripped, a=alpha_s(Q)/(2*pi).',
         order='Rows delta^-1, delta^0. Columns nu^-3 through nu^0. PS uses s_bg^delta.',
         real={k:np.array(v).tolist()for k,v in real.items()},
         soft={k:np.array(v).tolist()for k,v in soft.items()},D=D.tolist(),G=G.tolist(),
         delta_pole=G[0].tolist(),nu_poles=A.tolist(),nu_error=diff.tolist(),
         PS_predicted_poles=(real['PS'][1,:3]-diff).tolist(),
         P_minus_A=P,T_over_2=T2,H3=H3,H4=H4,H5=H5,total=H3+H4+H5,
         log_shift_check=control)
    if z==.5:
        import v20napair
        r=v20napair.estimate(.5)
        a=np.array(read("v20angpairgpl_check")['0.50']['sum'])[-1]
        out['old_chart_B_by_difference']=H5-float(r['finite'])-a
    return out
def arranged(data,third):
    ps=data['PS']
    real=dict(PP=matrix(data['PP'],'PP'),PG=matrix(data['PG'],'PG'),
              PS=matrix([ps['pole'],ps['finite']],'PS'))
    real.update(third)
    return real
def half(ps_path='v20na_refine_alt',pp_path='v20na_pp_26',pg_path='v20napg_34m'):
    hard=read('v20virt_faf')['H4'][1]
    Q=read('v20nags_half')
    third={k:np.asarray(Q[k]['coeffs'])for k in ('GS','SS')}
    soft=read('v20nasoft')['samples'][-1]['values']

    soft={k:soft[k]for k in ('PP','SS')}
    soft['PS']=read('v20nasoft_v')['samples'][-1]['PS']
    real=arranged(dict(PP=read(pp_path)['total'],PG=read(pg_path)['total'],PS=read(ps_path)),third)
    return assemble(.5,hard,real,soft)
def evaluate(z,level=1,H4=None,verbose=False):
    from v20na_angles import blocks
    from v20nags_sum import spectrum
    if not 0<float(z)<1:raise ValueError('open angle required')
    z=float(z)
    data=blocks(z,level)
    n,m,n3=[(8,5,12),(12,7,17),(15,9,22)][level]
    if H4 is None:
        from v20virt_fgrid import solve
        H4=solve(z,n,m,(1.36,1.11,2.0))['H4'][1]
    gs=spectrum(z,n3)
    third={k:matrix(v,k)for k,v in gs.items()}
    out=assemble(z,H4,arranged(data,third),data['S'])
    return out if verbose else out['total']
if __name__=='__main__':
    out=half()
    print('H3 H4 H5 sum',out['H3'],out['H4'],out['H5'],out['total'])
    print('nu residual',out['nu_error'])
    print('log shift check',out['log_shift_check'])
    p=ROOT/'results/v20na_half.json'
    p.write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf-8')
