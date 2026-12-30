"""A priori diagonal truncation bounds, all colours; conservative exponential constants."""
from v20rglobal import *
from v20vseries import norms,COLORS
from v20rconv_global import whole_local

# Each of RR and RV with coefficient one and UV with row sum at most 5.
FACTORS={'RR':1,'RV':1,'UV':5}
RADIUS=Q(1,400)
CENTER=8192
RHO=Q(1,4)
def bound_vv(U,L):
    """For z times the finite three-body term; |u|<=U<1, |log z|<=L."""
    if not 0<=U<1:raise ArithmeticError(U)
    h=1-U**2
    t=L/2-h.log()
    scale=4/h**12/(1-U)
    a=sum(at(t,x)for (b,c),x in norms().items()if not b)
    return (scale*a).abs_upper()
def whole_circle(d,r):
    """For all seven unweighted colours separately, z times the complete open spectrum."""
    r=element(r)
    t=arb(1)/d
    U0=1/(arb(d).sqrt()+arb(d-1).sqrt())
    U=(r+U0)/(1+r*U0)
    V=bound_vv(U,log_bound(d,r))
    A=load('rconv_global')
    C=arb(0)
    for cut,a in FACTORS.items():
        p=A[cut]['point']
        C+=a*arb(2)**p['C_exponent2']*d**p['tau_power']/(1-r)**p['H']
    return (V+z_bound(d,r)*C).abs_upper()
def archive_principal():
    """Bound each of the three R^m |c_{m-1,l}|. Physical sums, not separate period coordinates."""
    R=arb(Q(1,1<<224))
    logR=-R.log()
    # z goes once around |z|=R, with two additional adjacent sheets.
    T=logR+3*arb.pi()
    x=R/(1+(1-R).sqrt())**2
    V=bound_vv(x.sqrt(),T)
    A=load('rconv_global')
    C=arb(0)
    for cut,a in FACTORS.items():
        p=A[cut]['mellin']
        assert p['rho_inverse']<2**179 and p['beta_inverse']>=32
        # Enclose |z/(1-z)| in [R/4,4R]. 2^12 absorbs the extra winding.
        C+=a*whole_local(A[cut],R,arb(1)/3,4)*2**12
    # Below cell 4 the real sum vanishes, cell 4 is the discrepancy of the LP solutions.
    from v20rlog import vv,const
    z=vv(-1)
    lead=load('rjoin_lead')['coefficients']['-1']
    G=arb(0)
    t=T+1
    for i,c in enumerate(COLORS):
        p=lead[c]['log']
        for l in range(5):
            q=sp.sympify(p[l])if l<len(p)else sp.S.Zero
            q-=sum(sp.Rational(str(a))*y for a,y in zip(z[4,i,l],const))
            G+=abs(element(sp.expand(q)))*t**l
    # z E_LP=(1+r)^2 P_4(log r). Interpolate at sheet shifts -1,0,+1.
    B=(V+4*G+R*C).abs_upper()
    return [((1+T)**2*B).abs_upper(),((1+T)*B).abs_upper(),B]

def principal():
    """Uniform bound for z^m log(z)^l in z*C at R=1/400, per colour."""
    U=arb(RADIUS).sqrt()/(1+(1-arb(RADIUS)).sqrt())
    V=bound_vv(U,arb(1))  # treat log z as formal, Cauchy radius 1
    assert V<arb(2)**100
    cert=load('rad_bound')
    e=[cert[cut]['budgets']['400']['exponent'] for cut in FACTORS]
    assert e==[16965,27891,5289] and cert['collar_checks']==50
    B=V+sum(arb(2)**k for k in e) # UV matrix already included in this bound
    assert B<arb(2)**27892
    return [B.abs_upper()]*3
def recommended(w):
    """Outer Cauchy radius. This is a feasible choice, not an optimisation."""
    return 1-(1-abs(w))/32

def certified_tail(z,M,J=None,r=None):
    """An absolute analytical bound per unweighted colour. Accept rational or decimal z."""
    if M<0 or (J is not None and J<0):raise ValueError((M,J))
    with ctx.workdps(max(ctx.dps,145)):
        a=element(z)
        if not (0<a<1):
            if isinstance(z,arb):raise ValueError('need a sharper ball strictly inside (0,1)')
            if isinstance(z,str)and not (0<sp.Rational(z)<1):raise ValueError(z)
            if not isinstance(z,str)and not (0<z<1):raise ValueError(z)
        if 0<a<1:margin=min(a,1-a)
        else:margin=arb(10)**(-len(str(z))-2)
        more=max(0,int(float(-margin.log()/arb(10).log()))+2)
    with ctx.workdps(max(ctx.dps,145+more)):
        return _tail(z,M,J,r)
def _tail(z,M,J,r):
    if J is None:J=M
    z=element(z)
    w=angle(z,CENTER)
    if r is None:r=recommended(w)
    T=tails(CENTER,w,M,J,RHO,r,RADIUS,principal(),whole_circle(CENTER,r))
    return tuple((a/z).abs_upper()for a in T)
def sufficient(z,digits=32):
    """A sufficient diagonal order per unweighted colour using the smaller conformal disk."""
    z=element(z)
    w=angle(z,CENTER)
    r=recommended(w)
    B=principal()
    G=whole_circle(CENTER,r)
    def pair(m):return tails(CENTER,w,m,m,RHO,r,RADIUS,B,G)
    def ok(J):
        inner,outer=pair(J)
        return (inner+outer)<z*arb(10)**(-digits)
    l,k=-1,8
    while not ok(k):
        if not abs(w)<r<1:raise ArithmeticError('increase precision')
        l,k=k,2*k
    while k-l>1:
        t=(k+l)//2
        if ok(t):k=t
        else:l=t
    L=[(x/z).log()/arb(10).log()for x in pair(k)]
    return dict(z=z.str(23),w=w.str(23),r=r.str(23),M=k,
                inner_log10=L[0].str(14),outer_log10=L[1].str(14))
def summary():
    with ctx.workdps(145):
        B=principal()
        rho=element(RHO)
        q=z_bound(CENTER,rho)/arb(RADIUS)
        assert q<rho
        out=dict(radius='1/400',d=CENTER,rho='1/4',q=q.str(28),local=[a.str(28)for a in B],
                 target='absolute error below 1e-32 on C, per unweighted colour',
                 examples=[sufficient(z)for z in (Q(1,10000),Q(1,100),Q(1,2),Q(9,10),Q(99,100))])
        return out
if __name__=='__main__':
    y=summary()
    (RES/'v20rglobal_bounds.json').write_text(json.dumps(y,indent=1)+'\n',encoding='utf8')
    print(y)
