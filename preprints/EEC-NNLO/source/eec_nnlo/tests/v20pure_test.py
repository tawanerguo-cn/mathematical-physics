"""Independent unpolarized trace on the physical PP and PG charts."""
from v20pure_total import *
from v20pure_grid import evaluate as grid
from itertools import permutations,combinations
from scipy.optimize import brentq
import abel5
def independent(z,chart,X):
    r,l,w,d,p,t1,t2=X
    root=chart>=12
    if root:chart-=6
    phases=np.exp(1j*np.array([0,t1,t2]))
    pg=chart>=6
    scale=r*r*l*d
    if not pg:
        u=np.array([1.,r,r*l]);u/=u.sum()
        v=np.empty(3)
        v[list(list(permutations(range(3)))[chart])]=[1,w,w*d];v/=v.sum()
        F=np.stack([np.sqrt(u),np.sqrt(v)*phases],axis=1)
        D=np.eye(2);J=6
        scale*=w*w
    else:
        h=(chart-6)//2
        x=[r,r*l,1/r][h]
        t=(1-z)*x/(z+(1-z)*x)
        U=np.array([1,[r*l,r,l][h]])
        U=U/U.sum()
        V=np.array([1,d][::(-1 if chart%2 else 1)])/(1+d)
        D=np.array([[1.,0],[np.sqrt(t),np.sqrt(1-t)]])
        def recoil(w):return np.array([[0,np.sqrt(1-w)],*zip(np.sqrt(U),np.sqrt(w*V)*phases[1:])])
        s=lambda v,x:float(abs(np.linalg.det(np.stack([v,x])))**2)
        if not root:
            scale*=w*w;J=12/(1-w)
        else:
            def cond(x):
                lines=recoil(x)
                E=sum(s(v1,v2)for v1,v2 in combinations(lines,2))
                C0,C1=[sum(s(v,q)for q in lines) for v in D]
                return s(*D)*E-z*C0*C1
            if cond(1.)>=0:return None
            lo=np.sqrt(brentq(cond,0.,1.,xtol=1e-15))
            w=(lo+(1-lo)*w)**2
            J=24*(1-lo)/np.sqrt(w)/(1-w)
        F=recoil(w)
    s=lambda v,x:float(abs(np.linalg.det(np.stack([v,x])))**2)
    E=sum(s(v1,v2)for v1,v2 in combinations(F,2))
    f,g=[sum(s(v,q)for q in F)for v in D];W=s(*D)
    a=(1-W*E/(f*g))/(1-z)
    if a<=1:return None
    e0=g/W*np.expm1(p*np.log(a));e1=f/W*np.expm1((1-p)*np.log(a))
    first,second=D*np.sqrt([[e0],[e1]])
    cols=[first,F[0],second,*F[1:]] if pg else [first,second,*F]
    edges=np.array([s(x,y)for x,y in combinations(cols,2)])
    H=edges.sum();Y=[sum(s(q,v)for v in cols)for q in (first,second)]
    ang=s(first,second)*H/np.prod(Y)
    jac=np.log(a)/((1-z)*(1-a**(-p))*(1-a**(p-1)))
    weight=jac*np.prod(Y)/(2*H**2)
    R=np.prod(edges[1:7])/(edges[0]*H)**3
    val=weight*J*float(abel5.compute(edges))/192*R*edges[0]**2
    return val,np.log(R/scale),abs(ang-z),abs(weight-np.log(a)/(2*z*z*(1-z)))
def local():
    rng=np.random.default_rng(7741)
    errors=[]
    for z in [.25,.5,.75]:
        for j in range(16):
            pts=rng.uniform(.025,.925,(200,7));pts[:,5:]*=2*np.pi
            pts[0]=[.77,.82,.73,.81,.47,.20,-.27]
            pts[1]=[.33,.82,.96,.85,.47,2.82,3.04]
            pts[2]=[.73,.8,.42,.81,.47,2.92,3.07]
            val=point(z,j,pts)
            # Avoid trace instabilities of the independent 300-diagram check.
            idx=np.where((val[:,0]>1e-9)&(val[:,0]<10))[0]
            assert len(idx)>0,(z,j)
            i=idx[np.argmax(pts[idx,:5].min(axis=1))]
            r,l,da,dj=independent(z,j,pts[i])
            pred=r*np.array([l**k/factorial(k)for k in range(5)])
            dv=np.max(np.abs(val[i]-pred)/(1+np.abs(pred)))
            errors.append([dv,da,dj])
            assert dv<2.e-8 and da<1.e-10 and dj<1.e-10,(z,j,dv,da,dj)
    return dict(points=len(errors),trace_angle_jacobian_max=np.max(errors,axis=0).tolist())
def check():
    out=local();tests={}
    for z in [.25,.5,.75]:
        row=stored(z,True)
        assert abs(row['FFF']-row['H3']-row['H4']-row['H5_3g']-row['H5_exchange'])<1.e-10
        assert np.all(abs(np.array(row['nu_residual']))<[1.e-11,2.e-4,1.e-3,.04])
        assert row['stability']['lattice_discrepancy']<4.e-8
        L=cauchy(lambda b:tree(mp.mpf(str(z)),b,2,True))
        P,G=L[0],L[1]+L[2];x=row['real']
        predicted=np.array([[2*P[0],2*P[1]-34*P[0]/3],
                   [2*G[0],2*G[1]-26*G[0]/3+16*P[0]/3],[0.,8*G[0]/3]])
        actual=np.array([x['PP'],np.array(x['PG_low'])+x['PG_high'],x['GG']])[:,:2]
        diff=np.max(abs(predicted-actual),axis=0)
        assert np.all(diff<[2.e-11,2.e-4]),(z,diff)
        tests[str(z)]=dict(total=row['FFF'],leading_error=diff.tolist())
    out.update(assembled=tests)
    a=grid(.5,4,4,6,scale=0,smooth=True,tiny=1e-22)
    b=grid(.5,4,4,6,scale=0,smooth=True,tiny=1e-30,fast=False)
    D=np.max(abs(spectra(a)-spectra(b))/(1+abs(spectra(b))))
    assert D<1.e-6,D
    out['double_vs_wide_and_endpoint_shift']=D
    return out
if __name__=='__main__':
    a=check();print(a)
    export(a,'v20pure_check')
