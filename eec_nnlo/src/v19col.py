"""Integrated collinear image of S-O after the last soft integral. No angular fit."""
from v19insert import *
def col(b,m):
    h=1+b
    g1,g2,g3=[mp.gamma(1+j*b)*mp.exp(mp.euler*j*b)for j in (1,2,3)]
    k=cdr(-b)/mp.beta(h,h)
    a=m((1,0,0));d=m((0,1,0));t=m((0,0,0))
    def split(i,j):
        p=1+2*b+i*b;q=1+2*b+j*b
        u=mp.beta(p,q)
        return (2*mp.beta(p,q-1)-2*u+h*mp.beta(p,q+1),
                mp.beta(p-1,q-1)-2*u+mp.beta(p+1,q+1),u-2*mp.beta(p+1,q+1)/h)
    q,g,l=split(0,0);qx,gx,lx=split(1,0);qy,gy,ly=split(0,1)
    def at(F,N,f):
        S=2*F+N;U=(2*F-N)*a+2*N*d
        V=(2*F-N)*a+N*d;W=2*N*d
        reg=2*(F*q*U+V*(F*(qx-q)+N*(qy-qx)/2))+N*(g*U+W*(gx-g))+f*(l*U+W*(lx-l))
        qt,gt,lt=split(1,1)
        same=(2*F*N*qt+N*N*gt+f*(2*F-N)*lt)*t
        bare=g1*b*reg+g2*b*same/2
        overlap=2*(g1*g2/2*(S-N)*U+N*g1*g3*U/3+N*S*g2*g3*t/6)
        return k**2*g1**2*(bare-overlap)
    F=at(1,0,0);A=at(0,1,0)
    return [F,at(1,1,0)-F-A,A,at(1,0,1)-F,at(0,1,1)-A]
def trial(arg):
    x,n,r,N=arg;mp.dps=43
    R=[]
    for j in range(n//2+1):
        b=mp.mpf(r)*mp.expjpi(mp.mpf(2*j)/n)
        m=moment(b,N) if x=='C' else projection(mp.mpf(x),-b)
        R.append((b,col(b,m)))
    return [[mp.fsum((1 if j in (0,n//2)else 2)*(v[c]/b**k).real for j,(b,v)in enumerate(R))/n for k in range(5)]for c in range(5)]
def run():
    mp.dps=38
    src=check.load('v19insert')['points']
    out={}
    with Pool(3)as pool:data=pool.map(trial,[(x,*t)for x in src for t in ((20,'.021',60),(30,'.025',94))])
    for i,x in enumerate(src):
        a,b=data[2*i:2*i+2]
        dev=max(abs(u-v)/(1+abs(v))for p,q in zip(a,b)for u,v in zip(p,q))
        err=max(max(abs(v[0]),abs(v[1]-mp.mpf(w))/(1+abs(mp.mpf(w))))for v,w in zip(b,src[x]['S_minus_O_b3']))
        print(x,mp.nstr(dev,6),mp.nstr(err,6),flush=True)
        assert max(dev,err)<1.e-7
        out[x]=dict(values=b,scaled=dev,pole=err)
    (root/'results/v19col.json').write_text(json.dumps(dict(colors=names,powers=list(range(-4,1)),points=out),indent=1,default=str)+'\n')
if __name__=='__main__':run()
