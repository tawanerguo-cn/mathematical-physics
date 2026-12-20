"""All-angle secondary moments. The spin sum uses four real quadratic probes."""
from v20cmab_moment import *
from scipy.special import spence
zeta2=np.pi**2/6
def dirs(G):
    (g,d),(r,o),(t,s),(l,h)=G.y
    beta=d/(1+g);v=beta**2
    logg=G.rate['g']
    R=[]
    for k in (0,1,2):
        a=np.maximum(beta,.3)
        y=-np.log(g)/(2*a)
        for i in range(k):y=(y-1/(2*i+1))/(a*a)
        small=v<.13
        if np.any(small):
            value=0.;w=v[small]
            for i in range(20,-1,-1):value=value*w+1/(2*(i+k)+1)
            y[small]=value
        if any(logg):
            assert np.min(beta)>=.33
            R.append(factor(y,logg,-.5/beta**(2*k+1)))
        else:R.append(Logs({():y}))
    return R

def spin(G):
    (g,d),(r,o),(t,s),(l,h)=G.y
    a,b,A,B,X,Y,delta,S,u=kinematics(G.y)
    E=t*(1+g)/2
    U=t*(s*(g+d*o)+t*g*d*r)
    Dz=2*u*(A/E-X)/(t*d)
    Dx=4*u*S*delta/(t*d)**2
    I,J,K=dirs(G)
    den=3/(2*X*E)
    P=3*S*delta/(X*Y)
    ps={'avg':3*A*U/(2*X*E)-den*(1.5*Dz**2*(J-K)+3*Dx/8*(I-2*J+K)),
        'zz':-den*(Dz**2*(1.5*K-.5*J)+Dx*((J-K)*.5-(I-2*J+K)/8)),
        'xx':-den*Dx*(I-2*J+K)/4,
        'cx':-den*Dz*S*delta/(t*d)**3*(J-K)}
    ss={'avg':3*u*(1-1.5*(u/E**2)*(I-J)),
        'zz':-3*u*(u/E**2)*(1.5*J-.5*I)}
    return P,ps,ss

def virtual(G):
    e=G.rate;vals=dict(G.col('H'))
    (g,d),(r,o),(t,s),(l,h)=G.y;R=s+t*d
    a,b,A,B,X,Y,delta,S,u=kinematics(G.y)
    L={k:log(v,e[k])for k,v in zip(('a','b','A','B','X','Y','S','u','g','R','s','t'),(a,b,A,B,X,Y,S,u,g,R,s,t))}
    def Li(v,w,V,W):
        if not any(t!=0 for k,t in W.c.items()if k):return Logs({():spence(w)})
        assert not any(t!=0 for k,t in V.c.items()if k)
        return zeta2-spence(v)-V*W
    tri=(2*(Li(t,s,L['t'],L['s'])-Li(t*g,R,L['t']+L['g'],L['R']))+
         L['u']*(L['s']-L['R']))/(t*d)
    def box(i,j,z,Q,W):
        return Li(z,i,L[Q],L[W])-Li(j/i,u/i,L['A'if W=='a'else'B']-L[W],L['u']-L[W])+(L[W]-.5*L['u'])*L['S']
    vec=[1,L['a'],L['b'],L['S'],L['u'],tri,box(a,A,Y,'Y','a'),box(b,B,X,'X','b')]
    P,ps,ss=spin(G)
    out={}
    for name in ps:
        out[name]=sum(vals.get(name+str(i),0)*f for i,f in enumerate(vec))
    jac=t*d*d/g
    pp=P*out['avg']
    mm=2*sum(p*out[name]for name,p in ps.items())
    zz=sum(p*out[name]for name,p in ss.items())
    return [integrate(G,jac*f)for f in (pp,mm,zz)]

def transfer(G):
    """Soft and collinear matching for primary ordinary measurement, plus the change of mass."""
    e=G.rate
    (g,d),(r,o),(t,s),(l,h)=G.y
    a,b,A,B,X,Y,delta,S,u=kinematics(G.y)
    L={k:log(v,e[k])for k,v in zip(('a','b','A','B','X','Y','G','S','u','g'),(a,b,A,B,X,Y,delta,S,u,g))}
    P=3*S*delta/(X*Y)
    B0=8*(delta/a**2+delta/b**2+2*S*(1+u)/(a*b))
    Z=S*u/(A*B);Zc=delta/(A*B)
    Zlog=L['S']+L['u']-L['A']-L['B']
    Zclog=L['G']-L['A']-L['B']
    def li(v,w,V,W):
        if not any(t!=0 for k,t in W.c.items()if k):return Logs({():spence(w)})
        assert not any(t!=0 for k,t in V.c.items()if k)
        return zeta2-spence(v)-V*W
    em=L['S']+L['u']
    soft=(em+Zlog)*(em+Zlog)+2*li(Zc,Z,Zclog,Zlog)-6+6*L['S']-4*L['S']*L['S']
    # For b0=B/u, use Li2(-b0)=-Li2(B/b)-log^2(u/b)/2.
    b0=B/u
    co=L['B']-L['u']
    hlog=L['u']-L['b']
    dil=-li(B/b,u/b,L['B']-L['b'],hlog)-.5*hlog*hlog
    # 6 J = 3*(1+1/b0)^2 log(1+b0) -9/2 -3/b0
    v=B/b
    j= -3*hlog/(v*v)-4.5-3/b0
    if np.min(v)<.005 and all(c==0 for k,c in hlog.c.items()if k):
        mask=v<.005
        q=0.
        for i in range(8,0,-1):q=(3/(i+2)+q)*v[mask]
        j.c[()][mask]=q
    coll=4*em*co+4*co*co-3*em-6*co+9.5-4*zeta2+4*dil+j
    jac=t*d*d/g*P*B0/12
    contact=-(L['S']-L['G'])*zeta2-1.2020569031595942854
    return [integrate(G,jac*f)for f in (soft,coll,Logs({():1.}),contact)]
def sample(kind,n,scale=1,power=1):
    import time
    st=time.time()
    rows=np.array([(virtual if kind=='H'else transfer)(Grid(z,n,scale,power))for z in charts(kind)])
    print(kind,n,round(time.time()-st,2),np.max(abs(rows)),rows.sum(0)[:,-5:],flush=True)
    return rows
if __name__=='__main__':
    import sys
    for k in sys.argv[1:]:
        if k.isalpha():kind=k
        else:sample(kind,int(k))


