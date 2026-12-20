"""Full interval moment of the first RRg tensor row, pair 12 only."""
from v15gauss_run import *
def three(A,B,n,J):
    # sum_{k>=n} t_k / (n t_n), via the first order contiguous relation
    a,b,c=A;p,q=B
    den=[1,p+q,p*q]
    num=[1,a+b+c,a*b+b*c+a*c,a*b*c]
    w=mp.one;y=mp.zero
    for k in range(n):
        y+=w
        w*=(k+a)*(k+b)*(k+c)/((k+p)*(k+q)*(k+1))
    P=[]
    for j in range(J):
        v=den[j] if j<=2 else 0
        for i,x in enumerate(P):
            d=j+1-i
            v+=x*(sum(num[g]*mp.binomial(-i,d-g)for g in range(min(3,d)+1))-(den[d] if d<=2 else 0))
        P.append(v/(p+q-a-b-c+j))
    return y+w*n*mp.polyval(P[::-1],mp.one/n)
def moment(b,n=90,K=13):
    d=2*b+1
    return 6*common(b)*sum(v(b)*mp.rf(d,j)/mp.rf(6*b,j)*mp.beta(b+j+1,b+1)*three([d+j,d+j,b+j+1],[6*b+j,2*b+j+2],n,K)for (_,j),v in compact())
def laurent(n,K,L,r):
    xs=[mp.mpf(r)*mp.expjpi(mp.mpf(2*i)/L)for i in range(L)]
    vals=[moment(1-x,n,K)for x in xs]
    return [mp.fsum(x**(-j)*v for x,v in zip(xs,vals)).real/L for j in range(-2,1)]
def run():
    mp.dps=36
    b=mp.mpf(3)
    exact=moment(b,180,17)
    xx,ww=roots_jacobi(72,3,3)
    direct=6*sum(float(w)*norm(b)*fast(mp.mpf(float((1+x)/2)),b)/((1-float(x)**2)/4)**2 for x,w in zip(xx,ww))/128
    print("mom",exact,direct,direct/exact-1,analytic(None,b,True),flush=True)
    assert abs(direct/exact-1)<1e-10
    t=mp.mpf('1.1')
    diff=abs(analytic(None,t,True)/moment(t,180,17)-1)
    assert diff<mp.mpf('1e-25')
    a=laurent(90,13,22,'.026');b=laurent(180,17,30,'.015')
    err=max(abs(x-y)for x,y in zip(a,b))
    print('moment',b,err,diff,direct/exact-1)
    assert err<1e-18
    out=dict(scope='Born CDR RRg FFF first block only, detector 12, 6z(1-z) weight',powers=[-2,-1,0],coeff=[mp.nstr(x,20)for x in b],variation=float(err),angular_h3=float(direct/exact-1),hyper_h11=float(diff))
    (root/'results/v15g_moment.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
