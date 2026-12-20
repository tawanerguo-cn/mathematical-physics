"""Infer four-body Laurent coefficients through eps^0 via NLO matching.
FF,FA,Ff, fixed Born, MSbar at mu=Q. Not an independent four-body integration.
"""
from mpmath import mp
import json
from nlo import components,identical
from ibp_vv import hard
from ibp_three import tree_epsilon
from v4b_tree import ROOT,uv

def three(y,z,w):
    ly,lz,lw=map(mp.log,(y,z,w))
    r=-ly-lz-lw
    m=[mp.one,r,r*r/2-mp.pi**2/12,r**3/6-r*mp.pi**2/12-mp.zeta(3)/3]
    f0=y/z+z/y+2*w/(y*z)
    f1=-y/z-z/y-2
    t=[a*f0+b*f1 for a,b in zip(m,[0]+m)]
    hf,ha=hard(y,z,w,check=False)
    def coeff(s,j,h):
        return [-s*t[0],j*t[0]-s*t[1],j*t[1]-s*t[2]+h[0],j*t[2]-s*t[3]+r*h[0]+h[1]]
    return (coeff(2,2*lw-3,hf),coeff(1,ly+lz-lw-mp.mpf(11)/6,ha),
            coeff(0,mp.mpf(2)/3,(0,0)))

def angular(z,step=15,T=4):
    z=mp.mpf(z)
    if not 0<z<1:raise ValueError('0<z<1')
    h=mp.matrix(3,4)
    for i in range(-T*step,T*step+1):
        v=mp.mpf(i)/step
        r=mp.exp(-mp.pi*mp.sinh(v))
        x=1/(1+r)
        xm=r/(1+r)
        den=xm+(1-z)*x
        y=xm/den
        wt=mp.pi*mp.cosh(v)*xm*x/step*x*x*y*y/(2*den)
        a=(1-z)*x/den
        b=z*x*y
        for p,q,c in ((a,b,1),(b,a,2)):
            V=three(p,xm,q)
            for l in range(3):
                for j,u in enumerate(V[l]):
                    h[l,j]+=c*wt*u
    return h

def match(z,step=15,T=4,check=True):
    # Rows ordered in eps^(-2), eps^(-1), eps^0 for each component.
    h=angular(z,step,T)
    B=components(z)
    rr=tuple(tuple((B[i] if k==2 else 0)-h[i,k] for k in range(3)) for i in range(3))
    if check:
        t=tree_epsilon(z,2)
        assert max(abs(h[2,i+1]-2*t[i]/3)/(1+abs(t[i])) for i in range(3))<mp.mpf('5e-13')
        assert abs(rr[0][0]-2*t[0])<mp.mpf('2e-13')*(1+abs(t[0]))
    x=identical(z)
    gg=[[r[0],r[1],r[2]+c*x] for r,c in zip(rr,(2,-1))]
    ct=list(zip(*(uv(v) for v in zip(*rr))))
    return dict(tree4=rr,gg=gg,direct=rr[2],exchange_CF_CAminus2CF=x,UV=ct,virtual3=h.tolist())
def main(extra_only=False):
    mp.dps=39
    out={}
    if extra_only:out=json.loads((ROOT/'results/v4b_match.json').read_text())['points']
    for z in (('.01','.05','.95','.99') if extra_only else ('.1','.25','.5','.75','.9','.01','.05','.95','.99')):
        data=match(z,25 if float(z)>.9 else 18)
        coarse=match(z,19 if float(z)>.9 else 13)
        err=max(abs(q-w)/(1+abs(w)) for row,row2 in zip(coarse['virtual3'],data['virtual3']) for q,w in zip(row,row2))
        print(z,mp.nstr(err,5),mp.nstr(data['gg'],8),flush=True)
        out[z]=dict(data,mesh_difference=err)
    obj=dict(notes='MSbar, Q=mu. NLO matching, not direct integration. tree4,gg,direct columns [-2,-1,0], virtual3 [-2,-1,0,+1], UV [-3,-2,-1]. Rows FF,FA,Ff where present. UV rows FFF,FFA,FAA,FFf,FAf,Fff.',
             dps=mp.dps,steps=[13,18],steps_above_09=[19,25],T=4,points=out)
    (ROOT/'results/v4b_match.json').write_text(json.dumps(obj,default=str,indent=2)+'\n')
if __name__=='__main__':main()
