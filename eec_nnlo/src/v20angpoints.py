"""Open-angle bare R* angular subtraction through b^0, after integration.
Returns the v19 double flags separately. No finite bulk in this module.
"""
from functools import lru_cache
import argparse,itertools
import numpy as np
from scipy.special import spence
from v20ang import read,root,json,s,b,F,N,f,H,A,B,Z,V,T,names
from v19insert import moment,projection,mp
from v19extend import val2,extra
from v17check_moment import grid,exchange,cparam,CF,CA,F as NF
from v17check_double import hard as one_loop,arg,Z2,a as aa,b as bb,h as hh
from nlo import components,identical

@lru_cache(None)
def integrated():
    # Each hard polynomial through b^2 has only individual edge log powers.
    info=read('v20angdirect')
    q=np.zeros((5,3,5))
    for j,row in enumerate(info['hard'][2:]):
        for i,y in enumerate(row):
            z=s.sympify(y).subs({Z:s.zeta(2),V:s.zeta(3),T:s.zeta(4)})
            p=s.Poly(z,H,A,B)
            assert p.degree()<=j and not s.expand(z-z.xreplace({A:B,B:A}))
            keep=[1,H,A,H**2,A**2]
            assert set(p.monoms())<=set(s.Poly(sum(keep)+B+B**2,H,A,B).monoms())
            q[i,j]=[float(p.coeff_monomial(t)) for t in keep]
    return q
def real4jet(raw,old):
    """Kronecker combinations of k d and the four-body regular differences."""
    # Order GF, GA, Dq, E0, relative b^0 and b^1.
    G,A0,U,E=np.asarray(raw,float)[:,2:4]-old[:,2:4]
    z=np.pi**2/6
    t=np.array([-1.5,6.5-6*z])
    g=np.array([-11/6,67/9-6*z])
    p=np.array([2/3,-23/9])
    def mul(v,w):return [v[0]*w[0],v[0]*w[1]+v[1]*w[0]]
    return np.array([mul(t,2*G+4*E),
                     np.add(mul(t,2*A0-2*E),mul(g,2*G)),
                     mul(g,2*A0),np.add(mul(p,2*G),mul(t,4*U)),mul(p,2*A0)])
@lru_cache(None)
def Jdensity():
    tree=aa/bb+bb/aa+2*hh/(aa*bb)
    ef,ea=one_loop()
    jf=ef+tree*(H**2+7-5*Z2)
    ja=ea+tree*((A**2+B**2-H**2)/2+s.Rational(67,18)-5*Z2/2)
    return s.lambdify((*arg,Z2),[jf,ja,-10*tree/9],'numpy',cse=True)
def nlo0(x,n=80):
    """NLO analytic matching cross-check, including the identical-flavour piece separately."""
    u,v,g=grid(n)
    out=np.zeros(3)
    if x=='C':
        r=u[:,None];h=1/(1+r+r*u[None,:]);a=r*h;d=u[None,:]*a
        K=g[:,None]*g[None,:]*r*h**3*6*a*d*h/((a+d)*(a+h)*(d+h))
        terms=[(a,d,h,K) for a,d,h in itertools.permutations((a,d,h))]
        vals=cparam(2)
        c=np.array([float(s.Poly(vals,CF,CA,NF).coeff_monomial(t)) for t in (CF**2,CF*CA,CF*NF)])
        X=exchange(n)
    else:
        z=float(x)
        if not 0<z<1:raise ValueError('open angle only')
        D=v+(1-z)*u
        a=(1-z)*u/D;h=z*u*v/D
        K=g*(u*v)**2/(2*D**3)
        terms=[(a,v,h,K),(h,v,a,2*K)]
        with mp.workdps(45):
            c=np.array(components(mp.mpf(x)),float)
            X=float(identical(mp.mpf(x)))
    for a,d,h,K in terms:
        L=[np.log(t) for t in (a,d,h)]
        li=[spence(t) for t in (a,d,h)]
        S=[li[i]+li[j]+L[i]*L[j]-np.pi**2/6 for i,j in ((0,1),(1,2),(2,0))]
        J=Jdensity()(a,d,h,d+h,a+h,a+d,*L,*S,np.pi**2/6)
        out+=[np.sum(K*t) for t in J]
    G,A0,U=c-out
    return np.array([G+2*X,A0-X,U,-2*X])
@lru_cache(None)
def project(x,n=24,r='.022',Ngrid=82,withflags=True):
    """Return the integrated hard coefficients, old B4 projections, v19 flags.
    Arguments C or z as a string. Numeric Cauchy coefficient extraction.
    """
    if n%2:raise ValueError('even order')
    res=[]
    with mp.workdps(40):
        for j in range(n//2+1):
            u=mp.mpf(r)*mp.expjpi(mp.mpf(2*j)/n)
            m=moment(u,Ngrid,extra) if x=='C' else projection(mp.mpf(x),-u)
            T0=m((0,0,0));H1=m((1,0,0));A1=m((0,1,0));H2=m((2,0,0));A2=m((0,2,0))
            # These stencils reproduce b L, b^2 L^2 through b^2.
            ta=(4*H1-H2-3*T0)/2;tb=4*A1-A2-3*T0
            s0=H2-2*H1+T0;t0=2*(A2-2*A1+T0)
            Y=mp.beta(1+u,1+u)*(1+2*u)
            q=2*(Y-1)/(u)+(u-3)*Y/(2*(1+2*u))
            g=2*(Y-1)/(u)+Y/(1+2*u)*(-2+(1+u)/(2*(3+2*u)))
            p=Y/(1+2*u)*(1-1/(3+2*u))
            k=mp.exp(-mp.euler*u)/mp.gamma(1+u)
            old=[k*(2*H1+2*u*q*T0),k*(2*A1-H1+u*g*T0),k*u*p*T0,mp.zero]
            flags=val2(u,m) if withflags else [mp.zero]*5
            res.append((u,[T0,ta,tb,s0,t0]+old+flags))
        c=np.array([[float(mp.fsum((1 if j in (0,n//2)else 2)*(v[i]/u**j0).real for j,(u,v)in enumerate(res))/n) for j0 in range(4)]for i in range(14)])
    hard=np.zeros((5,3))
    for j in range(3):
        for r0 in range(j+1):
            # Log monomials of degree l in q[:,r0] already include b^l.
            for l,d in enumerate((0,1,1,2,2)):
                if d<=r0:hard[:,j]+=integrated()[:,r0,l]*c[l,j-r0+d]
    return hard,c[5:9],c[9:,:3]
def assemble(hard,old,flags,raw,replace=None):
    raw=np.array(raw,float).copy()
    if replace is not None:raw[:,2]=replace+old[:,2]
    y=hard.copy()
    y[:,1:]+=real4jet(raw,old)
    return y,y-flags
def evaluate(x,raw=None,order=18):
    """Returns R* integrated and R* integrated less the v19 flags, powers -2,-1,0.
    The last column is a scheme-dependent subtraction. Never add flags again to the first output.
    """
    from v20four import raw as four
    x=str(x)
    if raw is None:
        if x=='C' and order==18:order=14
        raw=four(x,order)[6:]
    return assemble(*project(x),raw)
def err(a,b):
    return float(np.max(np.abs(a-b)/(1+np.abs(b))))
def run(tag='v20four'):
    tab=read(tag)['points']
    cm=read('v20four_cm32')['points']
    tab['C']=dict(**cm['14'],coarse=cm['11'])
    results={}
    for x in list(read('v19extend')['points']):
        h,o,j=project(x)
        u=nlo0(x)
        nloerr=err(u,nlo0(x,62))
        J=np.array(read('v19extend')['points'][x]['values'],float)
        raw=np.array(tab[x]['raw'][6:],float)
        y,w=assemble(h,o,j,raw)
        e,d=assemble(h,o,j,raw,u)
        out=dict(hard=h.tolist(),old=o.tolist(),nlo=u.tolist(),nlo_change=nloerr,
                 flags_scaled=err(j,J),pole_nlo=e[:,:2].tolist(),less_flags_pole_nlo=d[:,1].tolist())
        if x in tab:
            out.update(order=tab[x]['order'],integrated=y.tolist(),less_flags=w[:,1:].tolist(),
                       nlo_grid=err(raw[:,2]-o[:,2],u),pole_scaled=err(y[:,1],e[:,1]))
            if 'coarse' in tab[x]:
                prev=tab[x]['coarse']
                yy,ww=assemble(h,o,j,prev['raw'][6:])
                out.update(coarse=yy.tolist(),finite_change=err(y[:,2],yy[:,2]))
        print(x,*(f'{v:.4g}' for v in [out['flags_scaled'],nloerr,out.get('nlo_grid',0),out.get('finite_change',0)]),flush=True)
        assert out['flags_scaled']<5.e-7 and err(h[:,0],j[:,0])<1.e-9
        results[x]=out
    return dict(scope='Integrated R* angular subtraction only. Born CDR dz b=-eps. Finite five-body remainder excluded.',colors=names,
                B4_order=['G_F','G_A','D_q','E_0'],powers=[-2,-1,0],four_source=tag,moment_source='v20four_cm32',points=results)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--tag',default='v20four')
    args=ap.parse_args()
    (root/'results/v20angpoints.json').write_text(json.dumps(run(args.tag),indent=1,allow_nan=False)+'\n',encoding='utf-8')
