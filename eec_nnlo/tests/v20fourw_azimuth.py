"""Independent direct azimuthal averages at fixed energies. The only
one-dimensional quadrature here is a test of all five Taylor orders.
Local counterterms at x=0,1 and the two moving lightlike poles are
integrated as unexpanded powers. The GPL solution never calls this test."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20fourw_period import R,Jet,ctx,start,half,get,evalk,events,root,json
from v20four_uv import de
import math,time

def series(u,c):
    # 2F1(1/2,1;c;u), with 0<=u<=1/2 in both branches.
    if u.is_zero():return Jet([1])
    n=max(2,math.ceil(55/(-math.log10(float(u)))))
    assert n<210
    v=Jet([1])
    for j in range(n-1,-1,-1):v=1+u*(R(j)+R(1)/2)/(j+c)*v
    return v
def direct(z,k,t,r,n):
    X,Y,g,A,V,m,J=events(z,k,t)
    Z=g*m/(A*V)
    roots=[None,R(0),R(1),-g/A,-Y/A,X/A,1+Y/A]
    a=V*Z;c=V*(1-Z)
    C={6:(a,c),10:(c,a),7:(g+a,X+c),11:(X+c,g+a)}
    d=4*V**2*Z*(1-Z);half=R(1)/2
    b=Jet([0,1])
    norm=(2+2*b).gamma()/(1+b).gamma()**2
    gamma=(1+b).gamma()*(half-b).gamma()/R.pi().sqrt()
    intervals=de(n,math.ceil(3.65*n))
    ans={}
    pw=lambda x,q=1:(q*b*x.log()).exp()
    for i in (0,6,10,7,11):
        js={0:(1,2,3,4,5,6),6:(0,1,2,3,6),10:(0,1,2,4,5),
            7:(0,1,2,3,4),11:(0,1,2,5,6)}[i]
        u,v=C.get(i,(R(1),R(1)))
        def f(x,j):return 1/(x-roots[j])if j else R(1)
        s=Z if i==6 else 1-Z if i==10 else None
        pref=gamma*pw(V**2/d)*pw(s,r-1)/V if s is not None else None
        acc={j:Jet([1/(u*r)if j==1 else -1/v if j==2 else 0])for j in js}
        if s is not None:
            edges=[R(0),s,R(1)]
            for j in js:acc[j]+=pref*f(s,j)*(pw(s,2)+pw(1-s,2))/2
        else:edges=[R(0),R(1)]
        for l,h in zip(edges,edges[1:]):
            for y,w in intervals:
                x=l+y*(h-l)
                U=u+(v-u)*x;D=d*x*(1-x)
                rho=D/U**2
                if i==0:F=Jet([1])
                elif rho<half:F=series(rho,1+b)/U
                else:
                    delta=V*abs(x-s)if s is not None else (U**2-D).sqrt()
                    F=gamma*pw(delta**2/D)/delta+2*b/(2*b-1)*series((delta/U)**2,1+half-b)/U
                raw=F*pw(x,r)*pw(1-x)
                for j in js:
                    q0=raw*f(x,j)
                    if j==1:q0-=pw(x,r)/(u*x)
                    if j==2:q0+=pw(1-x)/(v*(1-x))
                    if s is not None:q0-=pref*f(s,j)*pw(abs(x-s),2)/abs(x-s)
                    acc[j]+=b*w*(h-l)*q0
        for j in js:
            key=f'Y{i}_{j}'if i else f'U{j}'
            if not i:h=1
            elif j==0:h=((v-u)**2+d).sqrt()
            elif j==1:h=u
            elif j==2:h=v
            else:h=(1 if i in (6,7)else -1)*V*(roots[j]-(Z if j in (3,6)else 1-Z))
            ans[key]=acc[j]*norm*h
    return ans

def check():
    ctx.dps=104;ctx.cap=5
    z=R(1)/2;k=R(2)/5;t=R(9)/10
    x,y,g,A,V,m,J=events(z,k,t)
    rec={};st=time.time()
    for j in (1,0):
        r=2 if j else 1
        data=get(j)
        C=start(j,z,k,4)
        letters=[evalk(s,k,z)for s in data['letters']]
        a,U=half(data,letters,4,100,1,1-t,constants=C)
        ctx.cap=5
        phase=(Jet([0,1])*(z*(1-z)*(x*y)**2*m*(A if j else g)).log()).exp()
        q={s:Jet(list(u))/phase for s,u in zip(data['names'],zip(*U))}
        for n in (5,8):
            y0=direct(z,k,t,r,n)
            e=[max(float(abs(y0[key][h]-v[h]).upper())for key,v in q.items())for h in range(5)]
            rec[f'r{r}_n{n}']=e
            print(j,n,e,time.time()-st,flush=True)
            if n==8:assert max(e)<1.e-11
    return dict(z='1/2',k='2/5',t='9/10',states=52,dps=ctx.dps,check_max_by_b_order=rec)

if __name__=='__main__':
    (root/'results/v20fourw_azimuth.json').write_text(json.dumps(check(),indent=1)+'\n',encoding='utf-8')
