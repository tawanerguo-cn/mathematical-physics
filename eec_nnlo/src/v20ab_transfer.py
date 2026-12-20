"""Use all-mass analytic transfers in FFf instead of the local angular logarithms.

The independent pointwise identity is checked on the pre-existing u=.075 grid.
A second calculation integrates the reduced, soft-subtracted sphere only.
"""
import json,time,sys
from pathlib import Path
import numpy as np
from scipy.special import spence
from flint import ctx,arb
from v20ab_build import ROOT,bind
from v20ab_grid import gauss
from v20ab_R import poly
from v20ab_full import exact_offset

def chart(z,u,n,batch,components=False):
    a,w=gauss(n)
    # p=-log(1-x), q=-log(1-r). Factor all logarithms out of the sphere term.
    H=-np.log(u)
    p=H*a
    x=-np.expm1(-p)
    C=np.exp(-p)*(-np.expm1(-(H-p)))
    h=1-z*x
    y0=C/h
    W=z*x*y0
    D=1-z+z*u
    logZ=np.log(z*u/D)
    X=np.exp(-p)
    Y=1-y0
    G=8*(X+Y)**2*(X*Y-u)/(X*Y)**2+16*(((1+u)*W+u)/(X*Y)-1)
    born=(x*y0)**2*G/(24*h)
    scale=H*X
    q=(H-p)[:,None]*a
    r=-np.expm1(-q)
    r1=np.exp(-q)
    m=u/r1
    y=X[:,None]*(-np.expm1(-(H-p)[:,None]*(1-a)))/h[:,None]
    xx=np.broadcast_to(x[:,None],q.shape)
    data=batch(np.stack([xx,y,0*q+z,r],axis=-1).reshape(-1,4)).reshape(n,n,-1)
    pref=(xx*y)**2*m/(48*r1*h[:,None])
    term=pref*(data[:,:,0]+2*data[:,:,3])-4*born[:,None]*logZ
    reg=((term*(H-p)[:,None]*r1/r)@w)
    # Only elementary endpoint left in this chart: log(1-a).
    from numpy.polynomial.legendre import legvander
    M=legvander(2*a-1,n-1)
    coeff=np.array([-1]+[(-1)**(j+1)*(2*j+1)/(j*(j+1)) for j in range(1,n)])
    wr=w*(M@coeff)[::-1]+w*np.log((-np.expm1(p-H))/(1-a))
    value=float((scale*w)@reg+4*logZ*((scale*wr)@born))
    if not components:return value
    # Independently project the integrated collinear kernel at fixed u.
    t=a*a*(3-2*a)
    wt=w*6*a*(1-a)
    X=np.exp(-H*t);x=-np.expm1(-H*t)
    h=1-z*x;C=X*(-np.expm1(-H*(1-t)))
    y=C/h
    W=z*x*y
    Y=1-y
    G=8*(X+Y)**2*(X*Y-u)/(X*Y)**2+16*(((1+u)*W+u)/(X*Y)-1)
    B=(x*y)**2*G/(24*h)*H*X
    l=np.log(W*u)
    soft=(l+logZ)**2+2*spence(z*u/D)-6+6*np.log(W)-4*np.log(W)**2
    b=C/u;d=np.log(b)
    J=(1+b)**2/(2*b**2)*np.log1p(b)-.75-.5/b
    col=4*d*l+4*d*d-3*l-6*d+9.5-2*np.pi**2/3+4*spence(1+b)+6*J
    return np.array([value,(B*wt)@soft,(B*wt)@col])

def tables():
    def load(stem):return json.loads((ROOT/'results'/('v20ab_'+stem+'.json')).read_text(encoding='utf-8'))
    return [{r['z']:r for r in load(s)} for s in ['softall','coll','full_L2_44q','join_L2_44q']]
def contribution(s,c):
    with ctx.workdps(66):
        t=[arb(x)+arb(y) for x,y in zip(s['laurent'],c['laurent'])]
        t[-1]+=arb(0,arb(s['tail']).upper()+arb(c['tail']).upper())
        # ∫ du u^(nu-1) (p0+p1 log u+p2 log²u) = p0/nu-p1/nu²+2p2/nu³
        return np.array([float(t[2]),-float(t[1]),float(t[0])/2]),float(t[3]),t[-1].str(26)
def run():
    s,c,rr,whole=tables()
    out=[]
    fast=bind(False,True)
    b=bind(True,True)
    for z in s:
        start=time.time()
        lp,a,ball=contribution(s[z],c[z])
        # This has no use of the angular ln Lambda term or the angular collinear residue.
        p=poly(z)[0]-lp
        ys=[]
        for row in rr[z]['nodes']:
            u=row['u']
            k=chart(z,u,28,fast)
            residual=k+row['ps']-np.polynomial.polynomial.polyval(np.log(u),p)
            ys.append(dict(u=u,sphere_regular=k,weight=row['weight'],PS=row['ps'],bracket=residual))
        other=sum(t['weight']*t['bracket'] for t in ys)+exact_offset(z)
        base=whole[z]['full']-rr[z]['R']
        fixed=chart(z,.075,72,b,True)
        direct=next(q for q in json.loads((ROOT/'results/v20ab_table.json').read_text(encoding='utf-8'))['fixed_u_angular_tests'] if q['z']==z)['pp']*.075
        record=dict(z=z,soft_col_finite=ball,poly_part=lp.tolist(),poly_rest=p.tolist(),
              residual_plus_mass=other,recomposed_R=other+a,recomposed_FFf=base+other+a,
              FFf_difference=other+a-rr[z]['R'],fixed_u=.075,
              fixed_sphere_soft_col=fixed.tolist(),fixed_difference=float(sum(fixed)-direct),
              nodes=ys,elapsed=time.time()-start)
        print(z,ball,record['FFf_difference'],record['fixed_difference'],record['elapsed'],flush=True)
        out.append(record)
        (ROOT/'results/v20ab_transfer.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':run()
