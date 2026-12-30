"""Exact angular two-face insertions with cross ratio boundaries equal to 1."""
from v19insert import *
from v19angular import nested,F,N,f,Z,rows
def rate(b):
    h=1+b
    def split(i,j):
        x=2*i*b;y=2*j*b
        P=mp.beta(1+x,1+y)
        return (2*mp.beta(1+x,y)-2*P+h*mp.beta(1+x,2+y),
                mp.beta(x,y)-2*P+mp.beta(2+x,2+y),P-2*mp.beta(2+x,2+y)/h)
    G=mp.gamma(2*b)*mp.exp(2*mp.euler*b);J=mp.gamma(4*b)*mp.exp(4*mp.euler*b)
    XY=split(2,1);YX=split(1,2);q,g,l=split(1,1)
    def one(F,N,f):
        c=[2*F,2*N];d=[F*q-c[0]*G,N*g+f*l-c[1]*G]
        out=[]
        for i in (0,1):
            # grouped O-D and R-S so only removable singularities remain
            v=c[i]*((c[i]-N)*G**2+J*(N*G-d[1]))
            for m,j,k,w in ([(0,0,1,F)] if not i else [(1,1,1,N),(2,0,0,f)]):
                for a,t,x in [(j,k,XY[m]),(k,j,YX[m])]:
                    v+=w*x*(d[a]-(c[i]+c[a]-c[t])*G/2)
            out.append(v/2)
        return [*out,d[0]**2,d[0]*d[1]]
    a=one(1,0,0);d=one(0,1,0)
    return list(zip(a,[u-v-w for u,v,w in zip(one(1,1,0),a,d)],d,
                    [u-v for u,v in zip(one(1,0,1),a)],[u-v for u,v in zip(one(0,1,1),d)]))
extra=[(2,2,-2),(-2,2,2)]
def val2(b,m):
    k=cdr(-b)/mp.beta(1+b,1+b)
    return [k**2*(2*m(extra[0])*q+m(extra[1])*g+m((2,0,0))*u+2*m((0,2,0))*v) for q,g,u,v in zip(*rate(b))]
def trial(args):
    x,n,r,N=args;mp.dps=40
    w=[]
    for j in range(n//2+1):
        b=mp.mpf(r)*mp.expjpi(mp.mpf(2*j)/n)
        m=moment(b,N,extra)if x=='C' else projection(mp.mpf(x),-b)
        w.append((b,val2(b,m)))
    return [[mp.fsum((1 if j in (0,n//2)else 2)*(v[c]/b**l).real for j,(b,v)in enumerate(w))/n for l in range(3)]for c in range(5)]
def run():
    mp.dps=38
    x=check.load('v19insert')['points']
    with Pool(3)as pool:data=pool.map(trial,[(z,*t) for z in x for t in ((24,'.022',56),(32,'.029',94))])
    out={}
    q,g=nested()
    u=-3*F/2;v=-sp.Rational(11,6)*N+2*f/3
    pred=[mp.mpf(str(a.subs(Z,sp.zeta(2)).evalf(37)))for a in rows(2*q+g+u*u+2*u*v)]
    for i,z in enumerate(x):
        a,b=data[i*2:i*2+2]
        dev=max(abs(y-w)/(1+abs(w))for t,l in zip(a,b)for y,w in zip(t,l))
        norm=4*mp.pi**2-33 if z=='C' else projection(mp.mpf(z),mp.zero)((0,0,0))
        err=max(abs(y[0]/norm-w)for y,w in zip(b,pred))
        print(z,mp.nstr(dev,5),mp.nstr(err,5),flush=True)
        assert max(dev,err)<1e-7
        out[z]=dict(values=b,scaled=dev,pole=err)
    (root/'results/v19extend.json').write_text(json.dumps(dict(colors=names,powers=[-2,-1,0],points=out),default=str,indent=1)+'\n')
if __name__=='__main__':run()
