"""Elementary blocks of a dyadic series for the transported FAA double difference.
A block is compact, with one choice of roots, energy signs and radial sides.
Production quadrature uses the same integrand with a different change of variables.
"""
from v20np5b import fresh,point,np
count=32*len(fresh)
def compact(nodes,sector,z,mode=3,spin=2,tol=1.e-5,color=2):
    if not (0<=sector<count and mode in (3,4) and 0<z<1):raise ValueError('sector')
    u=np.asarray(nodes,float)
    if u.ndim!=2 or u.shape[1]!=7 or not np.all((u>0)&(u<1)):raise ValueError('open cube')
    j,i,h,k,_,_=fresh[sector//32]
    q=u[:,:5];s=-np.log(q)
    D=np.exp(-1.3*s-.04*s*s);L=(1.3+.08*s)/q
    e=np.ones((len(u),5));e[:,k]=-1
    for a in (0,1):
        flux=D[:,a] if not (sector>>a)&1 else 1/D[:,a]
        e[:,3+a]=flux/(1+flux)
        L[:,a]/=1+flux
    r=D[:,2:4].copy()
    for a in (2,3):
        if (sector>>a)&1:
            r[:,a-2]=2**q[:,a];L[:,a]=np.log(2.)
    w=D[:,4]/2;L[:,4]*=w
    if (sector>>4)&1:w=1-w
    x=np.c_[np.tile([j,i,h],(len(u),1)),e,r,2*np.pi*u[:,5:7],w,np.ones((len(u),2)),L.prod(1)]
    y=point(x,z=z,full=True,spin=spin,tol=tol,mode=mode,power=0,color=color)
    # Integral of the dummy-variable density r/2 against dlog r is one.
    v=(y[:,12]+(y[:,17]-y[:,18])*r[:,1]/2+(y[:,19]-y[:,20])*r[:,0]/2)*x[:,-1]
    return v,y[:,13]*x[:,-1]
def block(level,sector,start,length,z=.5,mode=3,spin=2,tol=1.e-5,color=2):
    if not (0<=level and start>=0 and length>0 and start+length<=1<<(7*level)):raise ValueError('index')
    n=1<<level
    x=np.array([[(int(s)>>(k*level))%n+.5 for k in range(7)] for s in range(start,start+length)])/n
    v,e=compact(x,sector,z,mode,spin,tol,color)
    return dict(sum=float(v.sum()/n**7),estimated_contraction_error=float(e.sum()/n**7),
                level=level,sector=sector,start=start,length=length,z=z,color=color)
