"""Change of integrated single subtraction within the connected convention.
b=-epsilon. Matrices below are in epsilon with powers -4..0."""
from v11residual import pts,constants,series,parts,mp,mul,sh,np,root,json,names,projection
from v11inclusive import ratio,init,b,Z,V,T,s,pol,geom
from functools import lru_cache
def vertex(b):
    J=mp.beta(b,2+2*b)*mp.beta(1+b,1+b)
    L=mp.beta(b,1+b)*mp.beta(1+b,2*b)
    return [b*b*t for t in (2*L+(b-3)*J/2,2*L+((1+b)/(6+4*b)-2)*J,(1-1/(3+2*b))*J)]
def exact():
    d=pol(ratio((1,1,1),3)*sum((-3*b)**j for j in range(5)))
    c=[pol(d*x) for x in (1+b*(3+b)/2,1+b*(1+(1+b)*geom(3)/2),b*(1-geom(3)))]
    for i,(v,m) in enumerate(zip(c,init())):
        assert not (v-b*m).expand().coeff(b,1) and v.coeff(b,0)==int(i!=2)
    return c
def coeff(e):
    k,q,g,p=constants(e)
    x,y,h=vertex(-e)
    return [k,q,g,p,k*(x-1),k*(y-x),k*h]
def marked(z,e):
    # U=(2F-N)H+N(A+B), V=N(A+B), zg=V/2.
    # Return epsilon^2 times the projected Wg in FFA and FAA.
    m=projection(z,e)
    hh,aa,ha,ab,l,h,a=[m(k) for k in ((2,0,0),(0,2,0),(1,1,0),(0,1,1),(0,0,0),(1,0,0),(0,1,0))]
    q,g,p,r,t,d,v=parts(-e)
    k=constants(e)[0]
    return [k*(2*ha+hh-e*((q+r)*a+h*t+l*q/2)),
            k*(aa+ab-ha+(aa-hh)/2-e*((t-r)*a/2+(a-h)*t/2+a*d+l*g/2))]
def shift(W,Wg,B,coef):
    k,q,g,p,x,y,h=coef
    G,A,D,E=B
    wg,wa=Wg
    zero=0*G
    coll=np.array([mul(q,2*G+4*E),mul(q,2*A-2*E)+2*mul(g,G),2*mul(g,A),2*mul(p,G)+4*mul(q,D),2*mul(p,A)])
    return mul(x,W)+np.array([zero,mul(y,wg),mul(y,wa),mul(h,wg),mul(h,wa)])+sh(coll)
def refw(z,k):
    ds=pts('v9dipole')[z]['independent'];mix=pts('v10match')[z]['colors']
    inner=np.array([2*np.array(ds[c],float)+np.array(mix[c]['mixed'],float) for c in names])
    return mul(inner,series(lambda e:[1/constants(e)[0]])[0])
def classify(z,coef,star):
    W=pts('v11weight')[z];U=pts('v13wg')[z];G=pts('v9cone_grid')[z]
    wg=star[:2];r=star[2:5];tr=star[-1,0]
    w=refw(z,coef[0])
    p=shift(w,wg,[*r,r[0]*0],coef)
    leading=np.array([0,-(1.5+11/6),-11/6,2/3,2/3])*tr
    assert max(abs(leading-p[:,1]))<1e-10*(1+tr)
    out={}
    for mesh,tree in [('14','16'),('21','22')]:
        g,a,d,e=np.array(G[tree],float)
        u=np.array(U[mesh])
        raw=shift(np.array(W[mesh]),u,[g,a,d,e],coef)
        err=raw-p
        mg=u-wg
        mg[:,2]-=2*(np.array([g,a])-r[:2])[:,2]
        def sc(x):return float(np.max(abs(x))/(1+tr))
        out[mesh]=dict(raw=raw.tolist(),regular=err[:,4].tolist(),marked_error=sc(mg[:,:3]),poles_error=sc(err[:,:4]))
    x,y=[np.array(out[j]['regular']) for j in ('14','21')]
    print(z,'marked',out['21']['marked_error'],'delta poles',out['21']['poles_error'],'finite change',sc(x-y),flush=True)
    return dict(projected=p.tolist(),mesh=out,finite_change_scaled=sc(x-y),finite_change=(y-x).tolist(),T0=tr)
def project(z):
    from v11residual import hard
    def h(e):
        x=mp.mpf(str(z))
        return marked(x,e)+hard(x,e)[:4]
    return series(h,n=16,r='.012')
def run():
    from multiprocessing import Pool
    mp.dps=39
    coef=series(coeff)
    for x in coef[4:]:
        assert abs(x[0])<1e-19
        x[0]=0
    for i,v in enumerate(exact()):
        t=np.array([float(v.coeff(b,j).subs({Z:s.zeta(2),V:s.zeta(3),T:s.zeta(4)}))*(-1)**j for j in range(5)])
        assert np.max(abs(t-series(lambda e:vertex(-e))[i]))<1e-11
    keys=list(pts('v13wg'))
    with Pool(3) as pool:rs=pool.map(project,keys)
    return dict(scope='CS minus box insertion, before double-unresolved compensation. Not an observable.',colors=names,powers=list(range(-4,1)),vertex_b=[str(t) for t in exact()],points={z:classify(z,coef,v)for z,v in zip(keys,rs)})
if __name__=='__main__':
    (root/'results/v13cs.json').write_text(json.dumps(run(),indent=1)+'\n')
