"""Massless vector EEC in the Born, dz, alpha_s/(2 pi) convention."""
import mpmath as m
from lo import A
from nlo import B
from ibp_pp import pp
from nlo_ss import components as ss
from ps_hpl import components as ps

def leading_nf(z,digits=24,extra=0):
    """Return the three color-stripped channels in increasing order (A,B_f,C_ff).
    C_ff multiplies C_F(T_F n_f)^2 and is NOT the sum over colors.
    """
    with m.workdps(max(m.mp.dps,digits+18+extra)+len(str(z))):
        s=str(z)
        primary=pp(s)
        mixed=ps(s,digits=digits,extra=extra)
        secondary=(m.mpf(0),*ss(s))
        return dict(pp=primary,ps=mixed,ss=secondary,
                    total=tuple(m.fsum(x) for x in zip(primary,mixed,secondary)))
def Cff(z,digits=24,L=0):
    """Stripped coefficient at L=log(mu^2/Q^2)."""
    with m.workdps(max(m.mp.dps,digits+10)):
        aa,bb,cc=leading_nf(z,digits)['total']
        f=-2*m.mpf(L)/3
        return +(cc+2*f*bb+f*f*aa)
def C(z,Nc=3,nf=5,charges=None,*,part=None,L=0,digits=20):
    """Color-weighted single channel. Never supplies zeros for missing parts."""
    if part=='ab_secondary':
        from ab_secondary import colored
        return colored(z,Nc,nf,L,digits)
    if part=='nf2':
        with m.workdps(max(m.mp.dps,digits+10)):
            return (Nc**2-1)/m.mpf(2*Nc)*(m.mpf(nf)/2)**2*Cff(z,digits,L)
    if part=='NS_VV_antenna':
        if L!=0:raise NotImplementedError('only at mu=Q')
        from amplitude_antenna import Cqqg_NS_antenna
        return Cqqg_NS_antenna(z,nc=Nc,nf=nf)
    if part in ['ggg','singlet_qqg']:
        from amplitude_gpl import Cggg
        if charges is None:
            if nf!=5:raise ValueError('give the electric charges')
            charges=(2,-1,-1,2,-1)
        if len(charges)!=nf:raise ValueError('charge count differs from nf')
        if part=='singlet_qqg':
            from amplitude_qqg import Cqqg_singlet
            return Cqqg_singlet(z,nc=Nc,charges=charges)
        return Cggg(z,nc=Nc,charges=charges,digits=digits)
    raise NotImplementedError('Full C unavailable. Specify part="nf2", "ab_secondary", "ggg", "singlet_qqg" or "NS_VV_antenna".')
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("z",nargs="?",default="0.5")
    p.add_argument("--digits",type=int,default=16)
    q=p.parse_args()
    m.mp.dps=q.digits+15
    for name,v in [('A',A(q.z)),('B',B(q.z)),('C (nf2 only)',C(q.z,part='nf2',digits=q.digits)),('C (ggg only)',C(q.z,part='ggg',digits=q.digits))]:
        print(name, m.nstr(v,q.digits))
    for ch in ['singlet_qqg','NS_VV_antenna']:
        print(ch+' only (machine precision)',str(C(q.z,part=ch)))
