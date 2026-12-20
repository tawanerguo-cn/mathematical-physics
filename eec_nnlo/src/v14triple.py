"""Local scalar triple-collinear expansion of the support-restricted five-body lift."""
from v13double import hard,inv,R,np,ct,five,kernel,bump,samples,iv,root,json,cols
from v13spin import spin
from v14quad import quad
from functools import lru_cache
from itertools import combinations
from mpmath import mp
pi=np.arccos(R(-1))
def onshell(p,r,x,S,t,ph,ps):
    P,K,L=p
    def dot(a,b):return a[0]*b[0]-a[1:]@b[1:]
    H=2*dot(P,K)
    def norm(a):return a/np.sqrt(-dot(a,a))
    d=norm(np.array([0,*np.cross(P[1:],K[1:])]))
    e=norm(np.array([0,*P[1:]])-P*(2*dot(np.r_[R(0),P[1:]],K)/H)-K*(2*dot(np.r_[R(0),P[1:]],P)/H))
    def axis(v):return np.cos(v)*d+np.sin(v)*e
    u=S-t/r
    a=np.sqrt(r*(1-r)*u)*axis(ph)
    A=r*P+(1-r)*u*K/H+a
    C=(1-r)*P+r*u*K/H-a
    n=axis(ph+ps)
    b=np.sqrt(x*(1-x)*t)*(n-K*2*dot(n,A)/(r*H))
    event=np.array([x*A+(1-x)*t*K/(r*H)+b,(1-x)*A+x*t*K/(r*H)-b,C,(1-S/H)*K,L])
    assert max(abs(dot(v,v))for v in event)<1.e-14 and max(abs(p.sum(0)-event.sum(0)))<1.e-14
    return inv(event)
def branches(Q,r,F,N,f):
    # parent Q -> intermediate P (fraction r), remaining c
    a,g,w=kernel(r,0)
    if Q==F:
        return [(F,N,F*(2/(1-r)-1-r)/2),(N,F,F*(2/r-2+r)/2)]
    return [(N,N,N*g),(F,F,f*w)]
def transfer(hardmass,frac,s,S,F,N,f):
    # return external and internal terms, raw normalization times S*t01
    val=np.zeros(2,dtype=R)
    for g in range(3):
        i,j=[u for u in range(3) if u!=g]
        T=(2*hardmass[i,j]+hardmass[i,g]**2+hardmass[j,g]**2)/(hardmass[i,g]*hardmass[j,g])
        Q=N if g==0 else F
        for i,j in combinations(range(3),2):
            t=s[i,j];r=frac[i]+frac[j];x=frac[i]/r
            for P,C,p in branches(Q,r,F,N,f):
                for k in range(3):
                    if k==0:
                        H=u=S;weight=(P+C-Q)/(2*P)
                    else:
                        H=r*hardmass[0,k];u=S-t/r
                        weight=(Q+P-C)/(2*Q)*(N if g in (0,k) else 2*F-N)/(2*P)
                    a=t/(H*u)
                    if u<=0 or a>=1:continue
                    q,v,w=kernel(x,0)+2*a*(1-a)*(bump(u,H)-u*np.array([-1.5,-11/6,2/3]))
                    m=F*q if P==F else N*v+f*w
                    val[int(k==0)]+=T*R(2)/3*(S/u)*(s[0,1]/t)*p*weight*m
    return val
@lru_cache(None)
def raw():
    from v9factor import read
    return {c:{name:[[(m,mp.mpf(int(w.p))/int(w.q)) for m,w in read(expr).terms()]for expr in pair] for name,pair in row.items()} for c,row in json.loads((root/'results/v9factor.json').read_text()).items() if c in cols}
def projected(M,frac,s,S):
    with mp.workdps(46):
        a,b=[mp.mpf(str(s[i,j]/S))for i,j in [(0,1),(0,2)]]
        x,y=map(lambda x:mp.mpf(str(x)),frac[:2])
        args=[0,0,a,b,1-a-b,x,y,1,1,1,0]
        pow0=[[v**i for i in range(20)]for v in args]
        def eval0(p):return mp.fsum(w*mp.fprod(pow0[j][int(k)]for j,k in enumerate(m)if k) for m,w in p)
        A,B,H=M[0,1],M[0,2],M[1,2]
        T=lambda u,v,w:(2*u+v*v+w*w)/(v*w)
        h={'G':T(H,A,B),'Q':T(A,H,B)+T(B,A,H)}
        out=[]
        for c in cols:
            out.append(sum(R(str(a*eval0(p)/eval0(d)))*h[k]for k,(p,d) in raw()[c].items()))
        return np.array(out)
def compare(S,law):
    p=hard();M=inv(p)
    r=R('.68');x=R('.43');ps=R('1.24')
    t={'fixed':S*R('.038'),'middle':S**R('1.5'),'inner':S*S*R('.39'),'deep':S*S*R('.003')}[law]
    frac=[r*x,r*(1-x),1-r]
    ev=[onshell(p,r,x,S,t,R('.23')+j*pi/2,ps)for j in range(4)]
    expect=iv@np.array([transfer(M,frac,ev[0],S,*v)for v in samples])
    born=projected(M,frac,ev[0],S)
    data=[]
    old=[]
    for s in ev:
        assert abs(s[0,1]/t-1)<1.e-9
        old.append(five()(s).sum(1)*S*t)
        data.append(np.array([quad(s) if law in ("inner","deep") or S<R("1e-7") else old[-1]/(S*t),ct(s)[0][:,0],spin(s)[:,0]])*S*t)
    v=np.mean(data,axis=0)
    err=lambda x,y:float(max(abs(x-y))/(1+max(abs(y))))
    errors=[err(v[0],born),err(v[1],expect.sum(1))]
    print(law,S,errors,'ratio',float(t/S**2),'internal',float(max(abs(expect[:,1]))),flush=True)
    if S==R('1e-6'):print(v,expect.T,born,flush=True)
    return dict(S=float(S),law=law,ld_error=err(np.mean(old,axis=0),born),scaled=errors,direct=v.astype(float).tolist(),scalar=expect.T.astype(float).tolist(),tree=born.astype(float).tolist())
if __name__=='__main__':
    out=[compare(R(s),k) for k in ['fixed','middle','inner','deep']for s in ['1e-4','1e-6','1e-8']]
    (root/'results/v14triple.json').write_text(json.dumps(dict(colors=cols,scope='S*s01 times 120/12 normalized trees, scalar lift and spin separately. Four rigid rotations. Spin not included in scalar comparison.',rows=out),indent=1)+'\n')
