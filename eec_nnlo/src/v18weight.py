"""C parameter. Integrate the two local Gauss solutions separately on half-intervals."""
from v18frobenius import C,series,binom,half,one,B,ctx
def weighted(h0,N):
    h=C(str(h0.real),str(h0.imag))
    def piece(v,r,a,b,c):
        t=series(a,b,c,N)*binom(r,N)
        s=half**v
        tot=C(0)
        for i in range(N):
            tot+=t[i]*s/(v+i);s*=half
        return tot
    def quad(a,b,c,l):
        r=c-a-b
        A=c.gamma()*r.gamma()*(c-a).rgamma()*(c-b).rgamma()
        D=c.gamma()*(-r).gamma()*a.rgamma()*b.rgamma()
        p=piece(h+l+1,h,a,b,c)
        p+=A*piece(h+1,h+l,a,b,1-r)
        p+=D*piece(h+1+r,h+l,c-a,c-b,1+r)
        return 6*p
    t=2*h+1
    return [B(t+l,4*h-1)*quad(t+l,t+l,6*h+l,l)for l in (0,1)]+[B(t+1,4*h-2)*quad(t,t+1,6*h,0)/B(h,h)/B(3*h,2*h)]
