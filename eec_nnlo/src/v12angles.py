"""Project both connected kernels with independent saved VV and four-body tables."""
from v11residual import *
from ibp_vv import colors,hard as one
from v12pair import F,C,f,A,B,H
cols=list(names)+['Fff']
@lru_cache(None)
def evaluator():
    data=json.loads((root/'results/v12pair.json').read_text())
    t=s.symbols('t0:4')
    hs=s.symbols('h0 h1 g0 g1')
    out=[]
    for key in ['RR_minus_I4','RV_plus_I4','model_minus_matched']:
        vals=[s.sympify(x,locals={str(y):y for y in (F,C,f,A,B,H,Z,V,*hs)}) for x in data[key]]
        for j in range(4):
            q=s.Poly(F*sum(t[i]*vals[j-i] for i in range(j+1)),F,C,f)
            out.extend(q.coeff_monomial(x) for x in colors)
    return s.lambdify((Z,V,H,A,B,*t,*hs),out,'mpmath',cse=True)
def proj(z,step):
    z=mp.mpf(str(z));res=[mp.zero]*72
    fun=evaluator()
    for i in range(-4*step,4*step+1):
        v=mp.mpf(i)/step;r=mp.exp(-mp.pi*mp.sinh(v))
        t=1/(1+r);u=r/(1+r)
        dt=mp.pi*mp.cosh(v)*t*u/step
        den=u+(1-z)*t;y=u/den
        fac=dt*t*t*y*y/(2*den)
        a=(1-z)*t/den;h=z*t*y
        for x,w,n in [(a,h,1),(h,a,2)]:
            m=-mp.log(x*u*w);z2=mp.zeta(2);z3=mp.zeta(3)
            t0=x/u+u/x+2*w/(x*u);t1=-x/u-u/x-2
            m2=(m*m-z2)/2;m3=m**3/6-m*z2/2-z3/3
            hs=[]
            for row in one(x,u,w,check=False):
                hs.extend([row[0]/t0,(row[1]-row[0]*t1/t0)/t0])
            values=fun(z2,z3,mp.log(w),mp.log(x),mp.log(u),t0,t1+m*t0,m2*t0+m*t1,m3*t0+m2*t1,*hs)
            for j,k in enumerate(values):res[j]+=n*fac*k
    return np.array(res,float).reshape(3,4,6).transpose(0,2,1)
def transfer(z,n):
    k,q,g,p=series(constants)
    G,A,D,E=np.array(pts('v9cone_grid')[z]['22' if n=='21' else '16'],float)
    W=np.array(pts('v11weight')[z][n])
    c=np.array([mul(q,2*G+4*E),mul(q,2*A-2*E)+2*mul(g,G),2*mul(g,A),2*mul(p,G)+4*mul(q,D),2*mul(p,A),G*0])
    return (np.vstack([mul(k,W),G*0])-sh(c))[:,:4]
def calc(z):
    mp.dps=44
    dr,dv,err=proj(z,22 if z>.9 else 16)
    hi=transfer(z,'21');lo=transfer(z,'14')
    vv=np.array([pts('ibp_vv')[z]['coeff'][str(c)] for c in colors],float)
    ref=pts('v11residual')[z]['21']
    model=np.array([pts('v10match')[z]['colors'][c]['extension'] for c in names],float)
    raw=np.array(ref['residual'])
    # Cross-check independent matched model route without counting the shared W twice.
    diff=dr[:5]+hi[:5]+err[:5]-(model+raw)[:,:4]
    aug=np.zeros((6,4))
    aug[:5,:3]=raw[:,:3]
    aug[:5,2]-=np.array(ref['W0_NLO'])
    ins=hi-aug
    rr=dr+ins;rv=dv-ins
    sc=lambda x:float(np.max(abs(x)/(1+abs(vv))))
    old=pts('v11fff')[z]
    print(z,'closure',sc(dr+dv+vv),'route',np.max(abs(diff))/(1+abs(vv[0,0])),'fff',rr[0]-old['RR'],'Fff',rr[5],flush=True)
    return dict(RR=rr.tolist(),RV=rv.tolist(),VV=vv.tolist(),rr_minus_insertion=dr.tolist(),rv_plus_insertion=dv.tolist(),insertion=ins.tolist(),model_error=err.tolist(),raw_mesh_shift=(hi-lo).tolist(),route_difference=diff.tolist(),scaled_sum=sc(dr+dv+vv))
if __name__=='__main__':
    from multiprocessing import Pool
    evaluator()
    zs=list(pts('v11fff'))
    with Pool(4) as pool:out=dict(zip(zs,pool.map(calc,zs)))
    (root/'results/v12angles.json').write_text(json.dumps(dict(colors=cols,powers=[-4,-3,-2,-1],scope='Born CDR, open dz, connected factorization. Same I4 on both sides. Mesh shifts diagnostic only.',points=out),indent=1)+'\n')
