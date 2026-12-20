"""Wall subtraction at fixed v and equilateral Dalitz point. Laurent in u=h-1."""
import numpy as np, mpmath as mp, json
from collections import Counter, defaultdict
from functools import cache
from scipy.special import roots_legendre
from v9cone_split import parent,O,x,H,U,a,b,c,root
from math import pi
cols=('FFF','FFA','FAA','FFf','FAf','S')
D=.75
w=2/3
lo,hi=.60,.88
@cache
def table():
    # Load exact four-body combined splitting function and exploit U=V.
    mv={11:U,7:H,27:2*U+c,12:a,20:b,28:a+b+c,15:H+U+a,23:H+U+b,24:c}
    out={}
    for k,rows in parent().items():
        M=Counter();data=defaultdict(lambda:O)
        for E,p in rows.items():
            q=tuple(sorted(11 if i==19 else i for i in E)); M|=Counter(q)
            data[q]+=p.compose(x,H,U,U,a,b,c,O,O,O,O)
        for i in sorted(M,key=lambda i:len(mv[i])):
            new=defaultdict(lambda:O)
            for E,p in data.items():
                new[tuple(j for j in E if j!=i)]+=p*mv[i]**(M[i]-E.count(i))
            data=new
        N=data[()]
        for i in M:
            while M[i] and not N%mv[i]:
                N=N/mv[i];M[i]-=1
        assert N==N.compose(x,H,U,U,b,a,c,O,O,O,O)
        assert M[12]==M[20] and M[15]==M[23]==2
        # a^m+b^m with P=ab and K=a+b
        sums=[O+2,a]
        for i in range(2,12):sums.append(a*sums[-1]-b*sums[-2])
        NN=O
        for t,q in N.terms():
            l,j=t[4:6]
            if l<j: continue
            NN+=q*x**t[0]*H**t[1]*U**t[2]*c**t[6]*b**j*(sums[l-j] if l!=j else 1)
        assert NN.compose(x,H,U,U,a+b,a*b,c,O,O,O,O)==N
        out[k]=(M,[[(*[int(t[i]) for i in [0,1,2,4,6]],float(q)) for t,q in NN.terms() if t[5]==j] for j in range(int(NN.degrees()[5])+1)])
    return out
def geometry(z,v,t):
    S=t*(1-z)/(z*(1-t));L=1-S;M=1-z*L;g=M+z*L*v
    A=L*v;B=L*M*(1-v)/g;C=z*L**2*v*(1-v)/g
    return (A,B,C,S,L,g)
def weight(z,v,t,u=0):
    A,B,C,S,L,g=geometry(z,v,t)
    W=(1-z)/(z*(1-t)**2)*L**5*S*(v*(1-v))**2/(2*g**3)
    if u==0:return W
    norm=(mp.exp(-mp.euler*u)*mp.gamma(1+u)/mp.gamma(2+2*u))**3/(1+u)
    return W*norm*(z*(1-z)/27*L**4*S**2*(v*(1-v)/g)**2)**u/mp.beta(1+u,1+u)**2
def residue(z,v,u,spin=True):
    T=mp.mpf(3)/4;w=mp.mpf(2)/3
    A,B,C,S,*_=geometry(z,v,T)
    x=A/(A+S*w);y=B/(B+S*w);X=x*(1-x);Y=y*(1-y)
    H=C/x/y;J=(A/2+S/3);K=(B/2+S/3)
    assert mp.almosteq(H+J+K,1)
    e=-u
    N=lambda a,b,c:(1-e)*(2*a+(1-e)*(b*b+c*c)-2*e*b*c)
    q=lambda x:2/x-3-e
    gg=lambda x:2*(1-x)**2/x
    ff=lambda x:2-4*x/(1-e)
    f=N(H,J,K)*q(X)*q(Y)/(6*J*K)
    def mixed(fun):return (K*N(K,H,J)*fun(X)*q(Y)+J*N(J,H,K)*fun(Y)*q(X))/(6*H*J*K)
    r=(J**2*Y*q(X)+K**2*X*q(Y))/(3*J*K*H) if spin else 0
    scale=6*weight(z,v,T,u)/(A*B*w*w)
    return [scale*j for j in [f,mixed(gg)+2*e*(e-1)*(2*e-1)*r,0,mixed(ff)+4*e*(2*e-1)*r,0,0]]
def geomfactor(u):
    # regularized u * wall prefactor / 2
    n=2+2*u;s=mp.sqrt(3)/2
    area=lambda n:2*mp.pi**((n+1)/2)/mp.gamma((n+1)/2)
    beta=mp.gamma(1+2*u)**2/mp.gamma(1+4*u)+mp.gamma(1+2*u)*mp.gamma(1-4*u)/mp.gamma(1-2*u)
    return 8*mp.pi**(n-1)*mp.gamma((3-n)/2)**2/(area(n)*area(n-1)*s**(n-1))*(2/s)**(4*u-1)*beta
def coefficients(z,v,mode):
    with mp.workdps(48):
        z=mp.mpf(str(z));v=mp.mpf(str(v));R=mp.mpf(str(hi))-mp.mpf('.75');L=mp.mpf('.75')-mp.mpf(str(lo))
        def at(u):
            if mode=='caps':g=(1+2*u)**2*mp.beta(1+u,1+u)/(mp.mpf(3)/16)**u
            else:g=geomfactor(u)*(L**(4*u)+R**(4*u))/2
            return [j*g for j in residue(z,v,u,mode=='wall')]
        f=at(0);d=mp.mpf('1e-13');a=at(d);b=at(-d)
        return np.array([[float(t),float((p-q)/(2*d)),float((p+q-2*t)/(2*d*d))] for t,p,q in zip(f,a,b)]).T
def gauss(n,l,r):
    x,w=roots_legendre(n);return (r+l)/2+(r-l)/2*x,w*((r-l)/2)
def faces(z,v,T,cut=None):
    # both measured legs may split. T and all coefficients are vectors.
    T=np.asarray(T,dtype=np.longdouble)
    A,B,C,S,*_=geometry(z,v,T)
    W=weight(z,v,T)
    out=np.zeros((len(T),6),dtype=np.longdouble)
    for A0,B0 in [(A,B),(B,A)]:
        h=C+B0*T*2/3;f=C/h;j=A0/2+S/3;k=S/3
        K=B0*(3-2*T)/3;r=K/2
        delta=B0*2/3*abs(T-D)
        m=(h+j)*(h+j+K)
        args=(f,h,j,K,k)
        if cut is not None:
            # excise two disjoint caps in the azimuth, map phi=x^2.
            scale=np.sqrt(r*r-delta**2)
            start=np.arccos(np.clip((r-B0*2/3*cut)/scale,0,1))
            xg,wg=gauss(96,0,1)
            phi=start[:,None]+(pi/2-start)[:,None]*xg**2
            weights=4/pi*(pi/2-start)[:,None]*xg*wg
            P=delta[:,None]**2+scale[:,None]**2*np.sin(phi)**2
        powers=[np.stack([q**i for i in range(17)]) for q in args]
        for name,(M,rows) in table().items():
            den=j**M[11]*h**M[7]*(2*j+k)**M[27]*(K+k)**M[28]*k**M[24]*f*(1-f)*A0*2/3
            co=[]
            for row in rows:
                if not row:co.append(np.zeros_like(T));continue
                e=np.array(row,dtype=np.longdouble)
                p=np.broadcast_to(e[:,5,None],(len(row),len(T))).copy()
                for ii,base in enumerate(powers):p*=base[e[:,ii].astype(int)]
                co.append(p.sum(axis=0)/den)
            d=M[12]
            if cut is not None:
                num=sum(q[:,None]*P**i for i,q in enumerate(co))
                val=(weights*num/P**d/(P+m[:,None])**2).sum(axis=1)
            else:
                def moments(p):
                    a=np.sqrt(r*r+p);b=np.sqrt(delta**2+p)
                    return 1/(a*b),(1/a**2+1/b**2)/(2*a*b)
                q1,q2=moments(0);s1,s2=moments(m)
                F=sum(q*(-m)**i for i,q in enumerate(co))
                G=sum(i*q*(-m)**(i-1) for i,q in enumerate(co) if i)
                val=(F*s2+(G+d*F/m)*s1)/(-m)**d
                if d==2:val+=(co[0]*q2+(co[1]-2*co[0]/m)*q1)/m**2
                else:val+=co[0]*q1/m**2
                for i in range(len(co)-1,d+1,-1):
                    assert i<=d+3
                    val+=co[i]*(1 if i==d+2 else (r*r+delta*delta)/2-2*m)
            out[:,cols.index(name)]+=3*val*W
    return out
def bywall(z,v,n):
    q=coefficients(z,v,'wall')
    for l,r in [(lo,D),(D,hi)]:
        t,g=gauss(n,l,r)
        q[1]+=g@(faces(z,v,t)-2*q[0]/abs(t-D)[:,None])
    return q
def caps(z,v,n,radius):
    q=coefficients(z,v,'caps')
    tau=radius**2
    bounds=[D+(1-2*D)*tau+i*2*np.sqrt(tau*(1-tau)*D*(1-D)) for i in [-1,1]]
    acc=q[1]+2*np.log(tau)*q[0]
    for l,r in [(lo,bounds[0]),(bounds[1],hi)]:
        # Logarithmic normal coordinate
        x,g=gauss(n,np.log(min(abs(l-D),abs(r-D))),np.log(max(abs(l-D),abs(r-D))))
        t=D+np.sign(l-D)*np.exp(x)
        acc+=(g*np.exp(x))@faces(z,v,t)
    x,g=gauss(n,-pi/2,pi/2)
    l,r=bounds
    t=(l+r)/2+(r-l)/2*np.sin(x)
    acc+=(g*np.cos(x)*(r-l)/2)@faces(z,v,t,tau)
    return acc
def run(z,v):
    wall=bywall(z,v,36)
    print(z,v,wall,flush=True)
    small=bywall(z,v,20)
    diff=coefficients(z,v,'scalar')[1]-wall[1]+(wall[1]-coefficients(z,v,'wall')[1])
    a=np.array([caps(z,v,36,r) for r in [.04,.02,.01,.005]])
    y=(4*a[1:]-a[:-1])/3
    f=(16*y[1:]-y[:-1])/15
    print('spin omission',diff,'mesh',small[1]-wall[1],'caps',a-wall[1],'extrapolated',f-wall[1],flush=True)
    return dict(z=z,v=v,double=wall[0].tolist(),single=wall[1].tolist(),wall_counterterm=coefficients(z,v,'wall').tolist(),single20=small[1].tolist(),spin_omission=diff.tolist(),caps=a.tolist(),extrapolated=f.tolist())
if __name__=='__main__':
    rows=[run(z,v) for z,v in [(.95,.4),(.9,.6),(.99,.25)]]
    (root/'results/v12ang.json').write_text(json.dumps(dict(columns=cols,T=[lo,hi],radii=[.04,.02,.01,.005],rows=rows),indent=1)+'\n')
