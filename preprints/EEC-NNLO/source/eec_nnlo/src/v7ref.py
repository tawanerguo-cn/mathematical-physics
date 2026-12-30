"""C-parameter leading-power moments and independent literature diagnostics.

Run from eec_nnlo with python src/v7ref.py. The LP terms are for the
event variable Cpar, not the small-z or the back-to-back limit of the EEC.
Only the first Cpar moment has a direct two-point EEC interpretation.
"""
from pathlib import Path
import csv, math, json, hashlib, tarfile
import numpy as np
from numpy.polynomial import Polynomial as P
import sympy as sp

R=Path(__file__).resolve().parents[1]
F=R/'results'
colors=['A','B','C_ant','D','FFf','Fff']
pi=sp.pi
z3,z5=sp.zeta(3),sp.zeta(5)
sc=-sp.Rational(2212,81)-67*pi**2/54+13*pi**4/15-770*z3/9
sf=sp.Rational(224,81)+10*pi**2/27+280*z3/9
def towers(scale=1):
    """Born cumulative, L=ln(6/C). HKMS 1411.6633 (78), (D1),(D3).
    sc,sf denote full two-loop logarithmic Laplace constants, Bell et al.
    (7.6). scale=1/2 instead would insert half-soft constants.
    """
    x,y,t,l=sp.symbols("CF CA TF_nf L")
    sca,snf=scale*sc,scale*sf
    q=sp.Rational
    b1=x*(2*pi**2/3-1)
    b2=(x**2*(-6*z3+1-17*pi**2/24+11*pi**4/36)
        +x*y*(sca/4+283*z3/18-73*pi**4/360+85*pi**2/24+q(493,324))
        +x*t*(snf/4-22*z3/9-7*pi**2/6+q(7,81)))
    g1=x*(3*l-2*l**2)
    g2=x*((4*t-11*y)/3*l**3
        +(y*(pi**2/3-q(169,36))-4*pi**2*x/3+11*t/9)*l**2
        +(y*(-6*z3+q(57,4)+11*pi**2/9)+x*(-4*z3+q(3,4)+pi**2)+t*(-5-4*pi**2/9))*l)
    g34=x*(-847*y**2/108+154*y*t/27-28*t**2/27)
    g33=x*(y**2*(11*pi**2/9-q(3197,108))-22*pi**2*y*x/3
          +y*t*(q(512,27)-4*pi**2/9)+64*x**2*z3/3+x*t*(2+8*pi**2/3)-68*t**2/27)
    g32=x*(y**2*(11*z3-q(11323,648)+497*pi**2/54-11*pi**4/90)
          +y*x*(-110*z3+q(11,8)-70*pi**2/27+4*pi**4/9)
          +y*t*(4*z3+q(673,162)-152*pi**2/27)
          +x**2*(8*pi**4/45-48*z3)+x*t*(32*z3+q(43,6)+8*pi**2/27)
          +t**2*(q(70,81)+8*pi**2/9))
    g31=(y**2*x*(11*sca/6+10*z5-361*z3/27-541*pi**4/540+892*pi**2/81+q(77099,486))
        +y*x**2*(452*z3/9+2*pi**2*z3+30*z5+q(23,2)+161*pi**2/72-49*pi**4/135)
        +y*x*t*(-2*sca/3+11*snf/6-608*z3/27+10*pi**4/27-520*pi**2/81-q(24844,243))
        +x**3*(53*z3-44*pi**2*z3/3+132*z5+q(29,8)+5*pi**2/4-8*pi**4/15)
        +x**2*t*(-208*z3/9-q(77,4)-31*pi**2/18+8*pi**4/135)
        +x*t**2*(-2*snf/3+176*z3/27+64*pi**2/81+q(3598,243)))
    g3=g34*l**4+g33*l**3+g32*l**2+g31*l
    sig=[g1,g2+g1**2/2+b1*g1,g3+g1*g2+g1**3/6+b1*(g2+g1**2/2)+b2*g1]
    pars={x:q(4,3),y:3,t:q(5,2)}
    def vec(p):
        return np.array([float(a) for a in sp.Poly(p,l).all_coeffs()[::-1]])
    ds=[-sp.diff(s,l) for s in sig]
    out=[vec(d.subs(pars)) for d in ds]
    # Orthogonal Laurent monomials after dividing by (N-1/N).
    n,f=sp.symbols('N f')
    full=sp.cancel(ds[2]/(2*x)).subs({x:(n**2-1)/(2*n),y:n,t:f/2})
    poly=sp.Poly(sp.cancel(n**2*full),n,f)
    mon=[n**4,n**2,1,n**3*f,n*f,n**2*f**2]
    byc={a:vec(sp.sympify(m).subs({n:3,f:5})*q(8,27)*poly.coeff_monomial(m)) for a,m in zip(colors,mon)}
    assert np.allclose(sum(np.pad(c,(0,6-len(c))) for c in byc.values()),out[2])
    return out,byc

def conv():
    """Independent transform of rounded momentum-space coefficients
    in 1411.6633 (A4),(A10),(A12), mu=Q. Cpar>0 so third-order delta drops.
    """
    s=float(sc*4/2+sf*sp.Rational(5,3))
    h=[1,.745808,2.27587,0]
    j=[[1],[-.608949,-.63662,.848826],[-2.26795,3.00401,-.441765,-1.0695,.360253],
       [0,4.45566,-11.905,5.36297,.169497,-.469837,.0764481]]
    soft=[[1],[1.0472,0,-1.69765],[1.75598+.012666*s,1.22136,-7.45178,1.03573,1.44101],
          [0,2.63481-.0309077*s,-19.1773-.021501*s,2.3245,10.299,-1.46525,-.611585]]
    # Laplace of x^(eta-1) = Gamma(1+eta) nu^-eta /eta.
    # Basis includes the delta at index 0 and D_k at k+1.
    ep=[P([1])]
    for i in range(1,7):
        ep.append((P([0,-1])*ep[i-1]+sum(float((-1)**k*sp.zeta(k))*ep[i-k] for k in range(2,i+1)))/i)
    m=np.array([np.pad(a.coef,(0,7-len(a.coef)))*math.factorial(max(i-1,0)) for i,a in enumerate(ep)]).T
    def tr(c):
        return P(m[:,:len(c)]@c)
    out=[]
    for n in range(1,4):
        y=sum(h[n-a-b]*tr(j[a])*tr(soft[b]) for a in range(n+1) for b in range(n-a+1))
        v=np.linalg.solve(m,np.pad(y.coef,(0,7-len(y.coef))))[1:2*n+1]
        out.append(v*(2*np.pi)**n*(-1.)**np.arange(2*n))
    return out

def integral(coef,x,n=1):
    # integral_0^x du u^(n-1) ln^k(6/u)
    v=x**n/n
    out=coef[0]*v
    for i,c in enumerate(coef[1:],1):
        v=(x**n*math.log(6/x)**i+i*v)/n
        out+=c*v
    return out

def extract():
    """Optional regeneration of published Cpar figure readouts, PyMuPDF 1.26.6."""
    import fitz
    for key,h in [('1603.08927','0469242f19217b3873806a2150fbc4128f7762acad40df5f3ee80cc8c5fb7cd5'),
                  ('1606.03453','41ab1a2ff746975e87c1e67ec44cdef347ae1a5ca7acdce35d2ef811579673a4')]:
        with tarfile.open(R/'refs'/('reference_'+key+'.tar.gz')) as t:
            b=t.extractfile('Cpar-Ccoeff.pdf').read()
        assert hashlib.sha256(b).hexdigest()==h
        with fitz.open(stream=b,filetype='pdf') as doc:
            d=doc[0].get_drawings()
        conv=np.poly1d(np.polyfit([d[i]['rect'].y0 for i in range(6,10)],[-5000,0,5000,10000],1))
        x0,x1=d[10]['rect'].x0,d[21]['rect'].x0
        pts=d[62]['items']
        if key=='1603.08927':
            # Shaded statistical band gives all bin centers even where the central line is clipped.
            p=np.array([[u.x,u.y] for _,u,v in pts])
            dx=(x1-x0)/50
            w,err=[],[]
            for x in x0+dx*(.5+np.arange(50)):
                v=conv(p[abs(p[:,0]-x)<.01,1])
                assert len(v)==(1 if len(w)==49 else 2)
                w.append(v.mean());err.append((v.max()-v.min())/2 if len(v)==2 else '')
            checks=[]
            for _,u,v in d[63]['items']:
                i=(u.x-x0)/dx-.5
                if abs(i-round(i))<.001:
                    checks.append(abs(conv(u.y)-w[round(i)]))
            assert len(checks)>=34 and max(checks)<1
        else:
            t=[conv(u.y) for _,u,v in pts if abs(u.y-v.y)<.0001]
            assert len(t)==48 and abs(50*(pts[0][1].x-x0)/(x1-x0)-2)<.001
    with (R/'data/v7ref_cpar.csv').open('w',newline='') as f:
        o=csv.writer(f);o.writerow(['C_lo','C_hi','fig1603_weighted','fig1603_half_band','fig1606_weighted'])
        for i in range(50):
            o.writerow([i/50,(i+1)/50,w[i],err[i],t[i-2] if i>=2 else ''])

def cpar(d):
    g=np.genfromtxt(R/'data/v7ref_cpar.csv',delimiter=',',names=True)
    x=(g['C_lo']+g['C_hi'])/2
    a=g['fig1603_weighted']; b=g['fig1606_weighted']
    assert np.all(np.isnan(b[:2])) and np.all(np.isfinite(b[2:]))
    A=float(sp.Rational(4,3)*(4*pi**2-33))
    B=float(10/3*(sp.Rational(18759,140)-7*pi**2-2728*z3/35)
       +16/9*(-sp.Rational(8947,224)+101*pi**2/24+2*pi**4/15-201*z3/7)
       +4*(-sp.Rational(209821,840)+247*pi**2/18-8*pi**4/15+7057*z3/35))
    assert abs(B-172.85901)<.00002
    shift=2*B+(5.636921636439109-4)*A
    J=[float(np.nansum(b*x**i)/50) for i in range(5)]
    K=[float(np.sum(a*x**i)/50) for i in range(5)]
    small=[integral(d[2],.04,i+1) for i in range(5)]
    eec=np.genfromtxt(F/'reference_1603_digitized.csv',delimiter=',',names=True)
    eecLO=eec['Fig4_LO'];finite=np.isfinite(eecLO)
    L=np.interp(eec['z_mid'],eec['z_mid'][finite],eecLO[finite])
    a0=.118/(2*np.pi)
    lo=3*np.mean(L)/a0
    nlo=3*np.mean(eec['Fig4_NLO']-L)/a0**2
    oldeec=np.where(np.isfinite(eec['Fig6_weighted_C']),eec['Fig6_weighted_C'],eec['Fig4_diff_rescaled'])
    LPtail=[]
    for k in (2,3,4,5):
        LPtail.append(dict(cut=k/50,figure=float(sum(b[k:])/50),LP=integral(d[2],k/50),
                 estimate=float(sum(b[k:])/50)+integral(d[2],k/50)))
    return dict(LO=A,NLO=B,Born_minus_total=shift,LO_1603_eec_interpolating_two_bins=lo,
      NLO_1603_eec_interpolating_two_LO_bins=nlo,NNLO_1603_eec=3*np.mean(oldeec),
      fig1603_cpar_midpoints=K,fig1606_cpar_above004_midpoints=J,below004_LP=small,
      fig1606_plus_LP=[j+s for j,s in zip(J,small)],fig1606_threshold_variation=LPtail,
      change_above004=(b[2:]-a[2:]).sum()/50,fig1603_assume_total_convert_to_born=K[0]+shift)

def moments1708():
    import endpoints
    from scipy.special import logit
    from v6nf2 import kernel,zs
    v=np.genfromtxt(F/'reference_1708_digitized.csv',delimiter=',',names=True)
    u,w=np.polynomial.legendre.leggauss(64)
    l,h=v['z_lo'],v['z_hi']
    z=((l+h)[:,None]+(h-l)[:,None]*u)/2
    q=(h-l)[:,None]*w/2
    def probes(z):return np.concatenate([6*z[...,None]*(1-z[...,None]),kernel(logit(z)[...,None])],axis=-1)
    p=probes(z)
    rows=[];windows=[];powervals=[]
    for n,label in enumerate(['A_analytic','B_analytic','C_Fig1_using_known_lower_orders'],1):
        c=v[label]
        def get(f):return np.array([float(b.subs(endpoints.color_subs(3,5,0))) for b in f(n)])
        g=get(endpoints.small);d=get(endpoints.back)
        def sing(z):
            return P(g)(np.log(z))/z+P(d)(np.log1p(-z))/(1-z)
        def edge(x,side):
            # On the missing side only that endpoint's singular part is used.
            # Log-distance quadrature resolves the endpoint polynomial.
            coef=g if side==0 else d
            t=(u+1)*16
            b=x*np.exp(-t)
            p_edge=np.column_stack((6*b*(1-b),kernel(((1-2*side)*logit(b))[:,None])))
            return ((16*w*P(coef)(np.log(b)))[:,None]*p_edge).sum(0)
        rho=sing(z)
        sub=c[:,None]+rho-(rho*w/2).sum(1)[:,None]
        assert np.allclose((sub*w/2).sum(1),c)
        mass=lambda dist: (p*(q*dist)[...,None]).sum(1)
        flat=mass(c[:,None]);loc=mass(sub)
        logw=mass(c[:,None]*(h-l)[:,None]/((logit(h)-logit(l))[:,None]*z*(1-z)))
        # An alternate direct reconstruction using the digitized lower orders.
        # The single clipped LO bin is omitted here along with its NLO and NNLO.
        digitized=v[['A_Fig1','B_Fig1','C_Fig1'][n-1]]
        assert np.all(np.isfinite(digitized[:-1])) and np.isnan(digitized[-1])
        byplot=mass(sub+(digitized-c)[:,None])
        for k in [0,1,2,4,6]:
            a=slice(k,len(c)-k)
            small=edge(l[k],0);back=edge(1-h[-1-k],1)
            tail=small+back
            rows.append(dict(order=n,drop_per_side=k,zlo=l[k],zhi=h[-1-k],small=small[0],back=back[0],
                 bulk=loc[a,0].sum(),LP_plus_residual=loc[a,0].sum()+tail[0],
                 flat=flat[a,0].sum()+tail[0],logit=logw[a,0].sum()+tail[0]))
            if k==0:
                powervals.append(loc.sum(0)+tail)
                rows[-1]['direct_95_bins_with_LP_tails']=byplot[:-1,0].sum()+small[0]+edge(1-h[-2],1)[0]
            if n==3 and k==0:
                val=loc.sum(0)+tail
                for i,x in enumerate(zs,1):
                    windows.append(dict(center=x,sub=val[i],flat=flat[:,i].sum()+tail[i],logit=logw[:,i].sum()+tail[i],
                        small=small[i],back=back[i]))
    with open(F/'EEC_NNLO_v6.csv') as f:
        v6=list(csv.DictReader(f))
    shift=2*powervals[1]+1.636921636439109*powervals[0]
    for j,(probe,baseline) in enumerate(zip(windows,v6),1):
        assert float(baseline['obs'])==probe['center']
        val=float(baseline['probe'])
        probe.update(shift=shift[j],v6=val,v6_minus_Born=val-probe['sub'],
                     v6_minus_total=val-probe['sub']+shift[j],
                     v6_minus_total_in_v6_SE=(val-probe['sub']+shift[j])/float(baseline['SE_cov']))
    return rows,windows

def moments_ref(cp,lp):
    # arXiv:2009.00281v3 Appendix B, R_1 and R_2 in the project convention
    f=sp.Rational(18759,140)-7*pi**2-2728*z3/35
    ff=-sp.Rational(8947,224)+101*pi**2/24+2*pi**4/15-201*z3/7
    fa=-sp.Rational(209821,840)+247*pi**2/18-8*pi**4/15+7057*z3/35
    a=4*pi**2-33
    u,v,t=[float(x) for x in (3*ff/2-21*a/8,3*fa/2+(sp.Rational(123,8)-11*z3)*a,
       3*f/2+(4*z3-sp.Rational(11,2))*a)]
    shifts=[3*u+6*v,-2*(u+v)/3,u/27,5*t,-5*t/9,0]
    assert abs(sum(shifts)-cp['Born_minus_total'])<1.e-9
    names=['LO','NLO','NNLO']
    return dict(order=names,
      ref_0903_tables_1_2_color_Cpar=[8816,285.4,3.31,-6930,-85.48,1123.5],
      ref_0903_tables_1_2_stat=[37,.4,.03,80,.07,.5],
      ref_0903_table_3_NNLO_Cpar_n1_to_n5=[3212.2,2220.9,1296.6,843.1,585.0],
      ref_0903_table_3_stat=[88.7,12,6.7,3.9,3.2],
      ref_0909_table_19_color_Cpar=[9800,290,7,-6870,-110,1120],
      ref_0909_table_19_uncertainty=[100,20,5,80,20,20],
      ref_0909_table_5_NNLO_Cpar_n1_to_n5=[4200,2332,1360.8,879.1,607.4],
      ref_0909_table_5_uncertainty=[100,2,.8,.5,.4],
      ref_0909_table_12_Cpar_gt_1e3_inverse=[8.59006,179.64,3930],
      ref_0909_table_12_uncertainty=[.00009,.01,6],
      ref_0909_table_12_plus_LP_only=[x+lp[3][s] for x,s in zip([8.59006,179.64,3930],names)],
      ref_2009_table_1_NNLO_Cpar_n1_to_n5=[3525,2231.7,1304.4,845.4,586.9],
      ref_2009_table_1_uncertainty=[3,.6,.3,.1,.1],
      ref_2009_lower_order_diff_in_quoted_errors=[(8.6332-cp['LO'])/.0005,(172.834-cp['NLO'])/.005],
      Born_minus_total_by_color=dict(zip(colors,shifts)))

def main():
    import sys
    if '--extract' in sys.argv:extract()
    d,c=towers()
    cross=conv()
    alt=towers(sp.Rational(1,2))[0][2]
    err=[float(max(abs(a-b))) for a,b in zip(d,cross)]
    assert max(err)<.01 and abs(d[2][-1]-512/27)<1.e-12
    lp=[]
    for x in (1e-6,1e-5,1e-4,1e-3,.01,.02,.04):
        lp.append(dict(cut=x,**{s:integral(a,x) for s,a in zip(['LO','NLO','NNLO'],d)},
            **{s:integral(a,x) for s,a in c.items()}))
    cp=cpar(d)
    m1708,w1708=moments1708()
    assert abs(m1708[0]['LP_plus_residual']-cp['LO'])<.004
    assert abs(m1708[5]['LP_plus_residual']-cp['NLO'])<.08
    assert abs(integral(d[2],1e-5)-36.37822)<.00001
    res=dict(coef_L_log6overC=[p.tolist() for p in d],NNLO_by_color={s:y.tolist() for s,y in c.items()},
        conv_maxabs=err,conv_maxabs_if_half_soft=float(max(abs(alt-cross[2]))),cuts=lp,
        tables=moments_ref(cp,lp),cpar=cp,eec1708=m1708,eec1708_signed_probes=w1708)
    (F/'v7ref.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    print('cross check',err,'LP cut',lp[1])
    print(cp)
    for i in [0,5,10,11,12,13,14]:print(m1708[i])
    for s in w1708:print(s)

if __name__=='__main__':main()
