"""Log-weighted azimuth moments in the right triple-collinear cap."""
from mpmath import mp
from v20np5fa_shape import records
from v20np5fa_kernels import save

def moments(a,b,t,logarithm):
    """Mean k^j log^m(1+2*t*cos(phi)+t^2)/(a+b*cos(phi))^2, j=0,1,2."""
    assert a>abs(b) and 0<=t<1
    if not b:
        return tuple(q/a**2 for q in ((0,t,2*t-t*t/4)if logarithm else (1,1,mp.mpf('1.5'))))
    h=mp.sqrt((a-b)*(a+b))
    s=t*(-b/(a+h))
    if logarithm:
        U=mp.zero
        T=2*mp.log1p(s)/h
        J=a*T/h**2+2*s/((1+s)*h**2)
    else:
        U=mp.one;T=1/h;J=a/h**3
    return J,(T-(a-b)*J)/b,(U-2*(a-b)*T+(a-b)**2*J)/(b*b)

def expand(poly,r,s,t):
    c=[mp.zero]*3
    for (i,j,l,k),v in poly.terms():
        c[int(k)]+=r**int(i)*s**int(j)*t**int(l)*int(v.p)/int(v.q)
    return c
def closed(pair,r,s,t,eta):
    _,_,M,N,D=pair
    m=expand(M,r,s,t);n=expand(N,r,s,t)
    d=expand(D,r,s,t)[0]
    a,b=m[0]+m[1],m[1]
    u=mp.fdot(n,moments(a,b,t,False))/d
    w=mp.fdot(n,moments(a,b,t,True))/d
    g=mp.log1p(t*t)-mp.zeta(2)*t*t/(1+t*t)**2
    return g*u-eta*w,(a,b,n,d,g)
def direct(args,t,eta,nodes):
    a,b,m,d,g=args
    x,w=nodes
    value=mp.zero
    for u,p in zip(x,w):
        z=mp.cospi((1+u)/2)
        k=1+z
        L=mp.log((1-t)**2+2*t*k)
        value+=p*(g-eta*L)*(m[0]+k*(m[1]+k*m[2]))/(a+b*z)**2
    return value/(2*d)

def radial_test():
    # A linearly varying test function has a nonzero lower endpoint.
    rows=[]
    for L in map(mp.mpf,['.076','1','1.8','3.6']):
        def f(a):
            h=1-a+a*L
            u=a*L/h
            return ((2+3*u-u**2)/h-2)/a
        val=mp.quad(f,[0,1])
        pred=mp.mpf('2.5')-2*mp.log(L)
        assert abs(pred-val)<mp.mpf('1e-40')
        rows.append(dict(L=float(L),direct=float(val),closed=float(pred)))
    return rows

def run():
    rows=[]
    with mp.workdps(58):
        gauss=mp.gauss_quadrature(90,'legendre')
        for f in ['q','g']:
            for j,pair in enumerate(records(f)):
                for v in [('.43','.28','.35'),('.2','.17','.83'),('.73','.63','.009')]:
                    r,s,t=map(mp.mpf,v)
                    c,data=closed(pair,r,s,t,1)
                    num=direct(data,t,1,gauss)
                    err=abs(c-num)/(1+abs(c))
                    rows.append(dict(fl=f,i=j,parameters=list(v),closed=mp.nstr(c,26),direct=mp.nstr(num,26),scaled_difference=float(err)))
        largest=max(v['scaled_difference']for v in rows)
        print('log moments',len(rows),largest,flush=True)
        assert largest<2e-19
        save('logshape',dict(entries=rows,max_discrepancy=largest,radial=radial_test()))
if __name__=='__main__':run()
