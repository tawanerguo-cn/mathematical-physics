"""H -> gg auxiliary antenna. Integrate three-body trees with and without a dipole power."""
from functools import lru_cache
from v11inclusive import s, b, Z, V, T, pol, simplex, ratio, root, json
from ibp_insertions import antenna_gg, logz, p, u, e, N, n, F, C, f, rep, poles

@lru_cache(None)
def trees():
    """Return b^2 times the five simplex integrals G,D,Gx,Dx,Dy, stripping k and colour."""
    def integral(i,j):
        def I(a,c,d):
            return simplex((1+a,1+i),(1+c,1+j),(1+d,1))
        r = sum((-b)**l for l in range(5))
        g = I(1,-1,-1)+I(-1,1,-1)+I(-1,-1,1)
        g += I(-1,1,1)+I(1,-1,1)+I(1,1,-1)
        G = pol((2*g+(12-4*r)*I(0,0,0))/3)
        D = pol(2*(I(-1,2,0)+I(-1,0,2)+2*b*r*I(-1,1,1)))
        return G,D
    G0,D0=integral(0,0)
    Gx,Dx=integral(1,0)
    Gy,Dy=integral(0,1)
    assert Gx==Gy
    return G0,D0,Gx,Dx,Dy

def physical():
    G,D,Gx,Dx,Dy=trees()
    k=ratio((),1)
    return {name:pol(k*val) for name,val in {
        'R_A':G, 'R_f':D, 'W_AA':3*Gx, 'W_Af':2*Dy-Dx, 'W_Ff':2*Dx,
        'single_ggg':Gx,'single_qqbar':Dx,'single_gq':Dy}.items()}

def coeffs(t):
    return [s.expand((-1)**j*t.coeff(b,j)) for j in range(5)]

def inclusive():
    """Independent two-leg inclusive RR in CA, CF, f, using n/N = 2 f (CA - 2 CF)."""
    h,rv,rr=antenna_gg()
    q,l=logz(0,2,0)
    assert poles(rv+rr+(q*q/2+l).subs(rep)+q.subs(rep)*h)==[0]*4
    t=rr.subs({e:-b,n:2*f,p:6*Z,u:V}).expand().xreplace({1/N:C-2*F,N:C})
    assert not t.has(N)
    return s.expand(t*b**4)

def model_error():
    """Compare the v10 + v11 model on two gluon legs to inclusive RR at unit mass."""
    from v11inclusive import init, geom, tc
    q,g,a=init()
    G,D,Gx,Dx,Dy=trees()
    K=pol(ratio((),1)**2)
    W=3*C**2*Gx + f*(C*(2*Dy-Dx)+2*F*Dx)
    d=C*g+f*a
    remainder=3*d*C*(G-2-2*b*g)+(2*F*q+d)*f*(D-2*b*a)
    core=W-2*C**2+b*remainder+b*b*d**2
    L=pol((1+2*b)**2*(2-2*Z*b*b+10*V*b**3-31*T*b**4)+(1+2*b)*b*((1+b)*geom(3)-4))
    J=pol(2*(1+b)*(1+2*b)*b*geom(3))
    c=pol(K*pol(ratio((1,1),2)*geom(1))**2)
    corr=C*c*(C*L+2*f*J)/4
    three=2*(C**2*tc('FAA_G')+C*f*tc('FAf_G')+F*f*tc('FFf_G'))
    diff=pol(K*core+corr+three)-inclusive()
    return [s.factor(t) for t in coeffs(diff.expand())[:4]]

def quadrature():
    """Direct simplex quadrature in the convergent domain, followed by extrapolation."""
    from mpmath import mp
    def rule(a,c):
        z,w=mp.gauss_quadrature(3,'jacobi',c-1,a-1)
        return [((1+x)/2,y/2**(a+c-1)) for x,y in zip(z,w)]
    def sample(t,i,j):
        a,c,d=t*(1+i),t*(1+j),t
        U=rule(a,c+d)
        Vv=rule(c,d)
        g=q=mp.zero
        for x,r in U:
            for v,w in Vv:
                y,z=(1-x)*v,(1-x)*(1-v)
                g+=r*w*(1+x**4+y**4+z**4+4*t*x*y*z/(1+t))/3
                q+=2*r*w*y*z*((y+z)**2-2*y*z/(1+t))
        k=t*t*mp.exp(-mp.euler*t)/mp.gamma(1+t)
        return g*k,q*k
    with mp.workdps(76):
        grid=[mp.mpf(j)/10000 for j in range(1,17)]
        rows=[]
        for t in grid:
            g,d=sample(t,0,0)
            gx,dx=sample(t,1,0)
            gy,dy=sample(t,0,1)
            rows.append([g,d,3*gx,2*dy-dx,2*dx,gx,dx,dy])
            assert abs(gx-gy)<mp.mpf('1e-65')
        M=mp.matrix([[(-t)**j for j in range(len(grid))] for t in grid])
        fit=M**-1*mp.matrix(rows)
        conv={Z:s.zeta(2),V:s.zeta(3),T:s.zeta(4)}
        errors={}
        for j,(k,val) in enumerate(physical().items()):
            errors[k]=mp.nstr(max(abs(fit[i,j]-mp.mpf(str(y.subs(conv).evalf(70))))
                                    for i,y in enumerate(coeffs(val))),8)
        assert max(map(float,errors.values()))<1.e-25, errors
        return errors

def main():
    vals={name:coeffs(t) for name,t in physical().items()}
    r=s.Rational
    # hep-ph/0502110 (4.6), (4.11), with N_F=2f.
    assert vals['R_A']==[2,r(11,3),r(73,6)-7*Z,r(451,12)-77*Z/6-50*V/3,
                         r(2729,24)-511*Z/12-275*V/9-71*T/8]
    assert vals['R_f']==[0,-r(4,3),-r(14,3),-15+14*Z/3,-r(93,2)+49*Z/3+100*V/9]
    check=quadrature()
    diff=model_error()
    assert diff[:2]==[0,0]
    assert not s.expand(diff[2]-C**2*(r(67,6)-2*Z)+13*(C+2*F)*f/9)
    assert not s.expand(diff[3]-C**2*(r(811,18)-55*Z/6-16*V)
                        -C*f*(2*Z-r(314,27))-F*f*(4*Z/3-r(130,27)))
    data=dict(scope='Auxiliary H->gg normalized to its CDR Born rate, unit mass. R and W include k. No EEC measurement.',
              epsilon_powers=[-2,-1,0,1,2],coefficients=vals,
              reference_R='hep-ph/0502110 eqs. (4.6),(4.11) checked to eps^2',
              jacobi_extrapolation_max_abs_difference=check,
              gg_model_minus_inclusive=dict(epsilon_powers=[-4,-3,-2,-1],coefficients=diff))
    print(data)
    (root/'results/v12gg.json').write_text(json.dumps(data,indent=2,default=str)+'\n')
if __name__=='__main__':
    main()
