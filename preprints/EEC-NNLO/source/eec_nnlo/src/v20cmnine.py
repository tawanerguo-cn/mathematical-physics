"""Independent C diagnostics from nine stripped Born spectra and two exact regular moments."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
if __name__=='__main__':
    from v20rfseven_guard import install
    install(890)
from v20cmnine_inputs import P,D,COLS,WEIGHTS,read,write,checksum,path
from scipy.interpolate import CubicSpline,PchipInterpolator,Akima1DInterpolator
from scipy.special import expit,roots_legendre
from math import fsum,factorial,comb
from functools import lru_cache
import numpy as np
def weight(x):return 6*x*(1-x)
def evaluate(c,l):return np.polynomial.polynomial.polyval(l,np.array(c))
def disp(val):return float(val)
def polmod(z,t,p,q):return evaluate(p,np.log(z))/z+evaluate(q,np.log(t))/t
def basis_moment(j,n,k):
    # integral x^n (1-x)^j log^k(x) dx
    return (-1)**k*factorial(k)*fsum((-1)**i*comb(j,i)/(n+i+1)**(k+1)for i in range(j+1))
def template(t,j,left):
    a=np.array(t,dtype=float)
    H=[]
    for k in range(len(a)):
        ls=basis_moment(j+1,0,k)
        rs=basis_moment(j,1,k)
        H.append((ls,rs,6*basis_moment(j+1,1,k))if left else(rs,ls,6*basis_moment(j+1,1,k)))
    return a@np.array(H)
def operands(info,ml,mr,terms='both'):
    useL=terms in ('both','left')
    L=[t if useL and t is not None else 0. for t in info['regular_small']]
    B=[0.]*4+(info['regular_back45']if terms in ('both','right')else[0.,0.])
    add=template(L,ml,True)+template(B,mr,False)
    def t(z,y):return y**ml*evaluate(L,np.log(z))+z**mr*evaluate(B,np.log(y))
    return t,add,useL and info['regular_small'][0]is not None
@lru_cache(None)
def panels(xs,n,lim):
    x=np.array(xs)
    intervals=np.r_[-lim,x,lim]
    t,w=roots_legendre(n)
    half=np.diff(intervals)/2
    u=(intervals[1:,None]-half[:,None]*(1-t)).ravel()
    W=(w*half[:,None]).ravel()
    z=expit(u);y=expit(-u)
    return u,z,y,W*z*y*np.array([y,z,6*z*y])
def basis(z,t,known,n=38,lim=65,gauge=.25,tail='cubic'):
    # t is log(z/(1-z)). First len(z) columns encode the node ordinates.
    # The last two encode unprescribed endpoint slopes.
    v,a,b,Q=panels(tuple(t),n,lim)
    N=len(z)
    mask=np.eye(N+2)
    def g(x,y):return x/(x+gauge*y)if known else np.ones_like(x)
    spl=CubicSpline(t,mask[:N]/g(z,1-z)[:,None],bc_type=((1,mask[-2]),(1,mask[-1])))
    value=spl(v)
    if not known:
        lo=v<t[0]
        value[lo]=mask[0]+np.expm1(v[lo,None]-t[0])*mask[-2]
    if tail=='quadratic':
        hi=v>t[-1]
        d=v[hi,None]-t[-1]
        value[hi]=spl(t[-1])+d*mask[-1]+.5*d**2*spl(t[-1],2)
    return (Q*g(a,b))@value
def constrained(z,info,F,ml=2,mr=2,terms='both',n=38,lim=65,gauge=.25,tail='cubic'):
    form,A,known=operands(info,ml,mr,terms)
    t=np.log(z)-np.log1p(-z)
    G=basis(z,t,known,n,lim,gauge,tail)
    y=1-z
    f=F-form(z,y)
    m=np.array(info['m'])
    S=info['singular_C'][0]
    B=G[:2,-2:]
    d=np.linalg.solve(B,m-A[:2]-G[:2,:-2]@f)
    v=A+G@np.r_[f,d]
    if not np.allclose(v[:2],m,atol=1.e-7,rtol=1.e-9):raise ArithmeticError((v,m))
    alpha=np.linalg.solve(B.T,G[2,-2:])
    coeff=G[2,:-2]-alpha@G[:2,:-2]
    def free():
        u=f*(1+gauge*y/z)if known else f
        nat=CubicSpline(t,u)
        ds=nat(t[[0,-1]],1)
        r=A+G@np.r_[f,ds]
        return dict(moment_gap=(r[:2]-m).tolist(),C=float(S+r[2]))
    plain=free()
    val=float(v[2]+S)
    assert abs(plain['C']-alpha@plain['moment_gap']-val)<1.e-7
    return dict(C=val,angular_weights=coeff.tolist(),moment_weights=alpha.tolist(),moments=v[:2].tolist(),
                condition=float(np.linalg.cond(B)),slopes=d.tolist(),free=plain,
                low_constant_known=known,analytical_template=A.tolist(),orders=[ml,mr],terms=terms,gauge=gauge,tail=tail)
def simple(z,info,F,ml=2,mr=2,terms='none'):
    form,A,known=operands(info,ml,mr,terms)
    w=weight(z);t=np.r_[0.,z,1.]
    q=np.r_[0.,w*(F-form(z,1-z)),0.]
    S=info['singular_C'][0]+A[2]
    d={k:float(S+fn(t,q).integrate(0,1))for k,fn in (('cubic',CubicSpline),('PCHIP',PchipInterpolator),('Akima',Akima1DInterpolator))}
    r=np.zeros((len(z)+2,len(z)))
    r[1:-1]=np.diag(w)
    d.update(angular_weights=CubicSpline(t,r).integrate(0,1).tolist(),terms=terms,orders=[ml,mr])
    return d

def completion(z,info,F,ml=2,mr=2,terms='both',n=38,lim=65,gauge=.5,tail='quadratic'):
    # Split at the two outermost observations. The shape is fixed in
    # between; only the two exterior intervals carry moment corrections.
    form,A,known=operands(info,ml,mr,terms)
    t=np.log(z)-np.log1p(-z); x,y=expit(t),expit(-t)
    u,a,b,Q=panels(tuple(t),n,lim)
    k=len(z)
    v=np.eye(k+2)
    g=(x*y)**gauge
    spl=CubicSpline(t,v[:k]*g[:,None])
    M=spl(u)/((a*b)**gauge)[:,None]
    d=spl(t,1)/g[:,None]-gauge*(1-2*x)[:,None]*v[:k]
    lo=u<t[0];hi=u>t[-1]
    r=a[lo,None]/z[0]; s=b[hi,None]/(1-z[-1])
    lr=np.log(r);ls=np.log(s)
    left=v[0];right=v[k-1]
    if known:
        M[lo]=r*(left+(d[0]/y[0]-left)*lr+v[-2]*lr**2)
    else:
        M[lo]=left+(d[0]/y[0])*(r-1)+v[-2]*(1-r)**2
    M[hi]=right-d[k-1]/x[k-1]*ls+v[-1]*ls**(3 if tail=='cubic'else 2)
    G=Q@M
    f=F-form(z,1-z)
    m=np.array(info['m'])
    S=info['singular_C'][0]
    uncon=A+G[:,:k]@f
    B=G[:2,-2:]
    c=np.linalg.solve(B,m-uncon[:2])
    w=uncon+G[:,-2:]@c
    np.testing.assert_allclose(w[:2],m,atol=1.e-9,rtol=1.e-11)
    alpha=np.linalg.solve(B.T,G[2,-2:])
    coeff=G[2,:k]-alpha@G[:2,:k]
    val=float(w[2]+S)
    plain=dict(moment_gap=(uncon[:2]-m).tolist(),C=float(S+uncon[2]))
    assert abs(plain['C']-alpha@plain['moment_gap']-val)<1.e-8
    return dict(C=val,angular_weights=coeff.tolist(),moment_weights=alpha.tolist(),moments=w[:2].tolist(),
                condition=float(np.linalg.cond(B)),curvatures=c.tolist(),free=plain,
                moment_adjustment=(G[2,-2:]*c).tolist(),low_constant_known=known,analytical_template=A.tolist(),
                orders=[ml,mr],terms=terms,gauge=gauge,tail=tail)

def raw_inputs():
    source=read('cmnine_inputs')
    a=read('nine')
    assert source['hashes']['nine']==checksum(path('nine'))
    assert a['complete']and a['preference']=='matched'
    z=np.asarray([float(t)for t in a['points']])
    assert np.all(np.diff(z)>0)and len(z)==9
    r=[a['points'][str(t)]for t in z]
    vals=np.asarray([[q['Born']['stripped'][c]for c in COLS]for q in r])
    weights=np.array(WEIGHTS,dtype=float)
    np.testing.assert_allclose(vals@weights,[d['Born']['EM']for d in r],atol=1e-6,rtol=1e-12)
    norms=np.array([d['weighted_three_scramble_se']for d in r])
    w=a['weighted_three_covariance'];ex=a['exchange_covariance']
    assert np.array_equal(w['order'],z) and np.array_equal(ex['angles'],z)
    assert ex['colors']==COLS[:3]
    e=np.array(ex['covariance'])
    cov=np.zeros((27,27))
    cov[:9,:9]=np.array(w['FFF_no_exchange'])+e[0::3,0::3]
    cov[9:18,9:18]=np.array(w['FFA_no_exchange'])+e[1::3,1::3]
    cov[:9,9:18]=e[0::3,1::3]
    cov[9:18,:9]=e[1::3,0::3]
    cov[18:,18:]=np.array(w['LC_or_direct_FAA'])
    M=np.eye(27)
    for j,t in enumerate(z):
        if t in w['LC_angles']:
            M[18+j,j]=-1/4;M[18+j,9+j]=-1/2;M[18+j,18+j]=1/4
    K=M@cov@M.T
    N=np.kron(weights[:3][None,:],np.eye(9))
    np.testing.assert_allclose(N@K@N.T,w['matrix'],atol=1e-7,rtol=1e-10)
    np.testing.assert_allclose(np.diag(N@K@N.T)**.5,norms)
    G=np.zeros((9,7))
    for i,d in enumerate(r):
        a=d['diagnostics']
        g=d['three_grid_diagnostics']
        def f(key,j):return g[key][j]or 0.
        G[i,:3]=[f('H4_cell_l1',j)+f('H4_face_l1',j)for j in range(3)]
        G[i,3:]=[a['FFf']['sum_abs_block_changes'],a['FAf']['diagnostic_scale'],a['Fff']['abs_error_bound'],a['S']['sum_abs_block_changes']]
    return source,z,vals,K,G
def diagnostics(curves,w,K,G):
    s=np.zeros((3,27))
    weights=np.array([c['angular_weights']for c in curves])
    for i in range(3):s[i,9*i:9*i+9]=weights[i]
    R=s@K@s.T
    grid=np.sum(abs(weights.T)*G,axis=0)
    return dict(covariance=R.tolist(),scramble_se=np.sqrt(np.diag(R)).tolist(),
                weighted_three_se=float((w[:3]@R@w[:3])**.5),
                deterministic_indicators=grid.tolist())
def analyze():
    source,z,v,K,G=raw_inputs()
    out=dict(colors=COLS,angles=z.tolist(),source=source['method']['mode'],
             convention='Born-normalized coefficient of a^3 per dz. C from integrating six z(1-z), stripped per color. Endpoints independent of the C reference.',
             caveat='All reconstructed C values are interpolation checks. Variations are not certified error bars. Sampling covariance covers FFF,FFA,FAA only. Grid indicators for the first three are H4 only, for FFf and S absolute block sums, for FAf its diagnostic scale, for Fff its input bound.')
    W=np.array(WEIGHTS,dtype=float)
    rows={}
    for j,c in enumerate(COLS):
        d=source['rows'][c]['numeric']
        m=d['m'];q=polmod(z,1-z,d['p'],d['q']);r=v[:,j]-q
        base=completion(z,d,r)
        global_test=constrained(z,d,r)
        alt={}
        for name,kw in (
            ('left1',dict(ml=1)),('left4',dict(ml=4)),('right1',dict(mr=1)),('right4',dict(mr=4)),
            ('unit_gauge',dict(gauge=1.)),('zero_gauge',dict(gauge=0.)),('cubic_tail',dict(tail='cubic')),
            ('no_low',dict(terms='right')),('no_high',dict(terms='left')),('no_ordinary',dict(terms='none'))):
            alt[name]=completion(z,d,r,**kw)
        verify=completion(z,d,r,n=70,lim=85)
        assert abs(verify['C']-base['C'])<1.e-6,(c,verify['C']-base['C'])
        row=dict(raw=v[:,j].tolist(),regular=r.tolist(),weighted_regular=(weight(z)*r).tolist(),
                 primary=base,slope_stress=global_test,variants=alt,plain=simple(z,d,r),subtracted=simple(z,d,r,terms='both'),
                 singular_C=d['singular_C'][0],quadrature_recheck=verify['C']-base['C'])
        drops={}
        for name,skip in (('small',(.01,)),('back',(.99,)),('both',(.01,.99)),('left_next',(.05,)),('right_next',(.95,)),('next',(.05,.95))):
            y=~np.isin(z,skip)
            drops[name]=dict(C=completion(z[y],d,r[y])['C'],plain=simple(z[y],d,r[y])['cubic'])
        row.update(dropped=drops)
        if d['regular_small'][0]is None:
            # Sensitivity if a future calculation fixes the missing constant.
            # These basis runs are not candidate endpoint measurements.
            def hypothetical(a):
                trial=dict(d,regular_small=[a-d['q'][0],*d['regular_small'][1:]])
                return completion(z,trial,r)['C']
            a0=hypothetical(0.)
            derivative=hypothetical(1.)-a0
            assert abs(hypothetical(100.)-a0-100*derivative)<1.e-8
            row['future_low_constant']=dict(scope='Only a response coefficient. C with independently known physical z^0 constant c0 = intercept + coefficient*c0.',intercept=a0,coefficient=derivative)
        rows[c]=row
    out['rows']=rows
    out['sampling']={k:diagnostics([rows[c][k]for c in COLS],W,K,G) for k in ('primary','plain','subtracted','slope_stress')}
    # Only now consult the independent C integrations.
    ref=read('cmjoin')
    assert list(ref['colors'])==COLS
    out['direct_source']=checksum(path('cmjoin'))
    direct=np.array([ref['colors'][c]['total']for c in COLS])
    for j,c in enumerate(COLS):
        row=rows[c]
        assert abs(ref['colors'][c]['singular']-row['singular_C'])<1.e-8
        row['direct_C']=float(direct[j])
        row['difference']=row['primary']['C']-row['direct_C']
        row['weighted_difference']=row['difference']*float(W[j])
        print(c,'ref %.6g primary %.6g gap %.6g'% (direct[j],row['primary']['C'],row['difference']),
              'plain %.6g sub %.6g free %.6g'%(row['plain']['cubic'],row['subtracted']['cubic'],row['primary']['free']['C']),
              'omit',*[round(val['C'],3)for val in row['dropped'].values()],flush=True)
    out['weighted']={}
    cards=[('primary',lambda r:r['primary']['C']),('plain',lambda r:r['plain']['cubic']),
        ('subtracted',lambda r:r['subtracted']['cubic']),('free',lambda r:r['primary']['free']['C']),('slope_stress',lambda r:r['slope_stress']['C'])]
    cards+=[(n,lambda r,n=n:r['variants'][n]['C'])for n in rows['FFF']['variants']]
    cards+=[('omit_'+n,lambda r,n=n:r['dropped'][n]['C'])for n in rows['FFF']['dropped']]
    for name,fn in cards:
        out['weighted'][name]=float(sum(float(w)*fn(rows[c])for c,w in zip(COLS,W)))
    out['weighted']['direct']=float(direct@W)
    out['profiles']={name:[float(fn(rows[c]))for c in COLS]for name,fn in cards}
    out['profiles']['direct']=direct.tolist()
    out['direct_diagnostics']=dict(H4=ref['diagnostics']['H4_diagnostic_used'],
        H4_weighted_L1=ref['diagnostics']['H4_weighted_triangle'],H5_three_scramble=ref['H5_sampling']['nf5']['overall_se'],
        H5_three_grid=ref['diagnostics']['H5_weighted_3g_and_ex_grid'])
    out['method']='Local exterior moment corrections. On measured intervals interpolate sqrt(z(1-z)) times the template-subtracted R against log odds, with not-a-knot cubic splines. Prescribed value and derivative at each exterior interval. No C data in any angular estimator. The global-slope run is an instability check.'
    out['input_hashes']=source['hashes']
    print('EM',out['weighted'])
    print('diagnostics',out['sampling']['primary'])
    write('cmnine',out)
    return out
if __name__=='__main__':analyze()
