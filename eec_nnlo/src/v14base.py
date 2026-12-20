"""Separate the compact arc where the third hard leg is nearest.
Compute the two-ended complement via incomplete Beta derivatives."""
from v14direction import *
def basepiece(a,b,n):
    A=1+a;B=1+b;g=mp.mpf(B)/A
    K=mp.mpf(a)*b/(A*B);z=g/(1+g)
    # i0 = int log(1+gx)/x ; i1 = int log x log(1+gx)/x ; i2 = int log(1+gx)^2/x
    i0=-mp.polylog(2,-g);i1=mp.polylog(3,-g)
    v=mp.log1p(g)
    # int_0^v y^2/(1-exp(-y)) dy
    i2=v**3/3+2*mp.zeta(3)-v**2*mp.polylog(1,1-z)-2*v*mp.polylog(2,1-z)-2*mp.polylog(3,1-z)
    # Incomplete B_z(j,j) and its two derivatives by differentiating a recurrence.
    # B_z(p+1,q+1)=pq/[(p+q)(p+q+1)] B_z(p,q)
    # + z^p(1-z)^q [(p+q)z-q]/[(p+q)(p+q+1)].
    Z=z;P=z*(mp.log(z)-1);Q=-(1-z)*mp.log1p(-z)-z
    coef=mp.mpf(1);H=mp.mpf(1)
    for j in range(1,n+1):
        coef*=K*2*(2*j-1)/j
        alpha=-coef/(2*j)
        i0+=alpha*Z
        i1+=alpha*(P-Q-mp.log(g)*Z)
        i2+=-2*alpha*(H*Z+Q)
        S=2*j;D=S*(S+1)
        w=(z*(1-z))**j
        T=(j*j*Z+w*(S*z-j))/D
        P=(j*j*P+j*Z+w*((S*z-j)*mp.log(z)+z)-(2*S+1)*T)/D
        Q=(j*j*Q+j*Z+w*((S*z-j)*mp.log1p(-z)+z-1)-(2*S+1)*T)/D
        Z=T
        H+=mp.mpf(1)/S+mp.mpf(1)/(S+1)
    return np.array([i0,-i0,i2+2*mp.log(A)*i0-2*i1],float)
def compact(a,b,n):
    # Difference lives on B_min < min(t,1), a compact set for a,b>0
    U,W=rule(n)
    cuts=walls(a,b)
    out=np.zeros(3)
    for x,y in zip(cuts,cuts[1:]):
        for u,w in zip(U,W):
            l=x+(y-x)*np.sin(pi*u/2)**2;t=exp(l)
            d=sqrt(a);e=sqrt(b*t)
            if (d-e)**2>=min(1,t):continue
            f=moments(t,a,b)
            m=min(0,l)-f[0]
            q=4*d*e/(sqrt(1+t+(d+e)**2)+sqrt(1+t+(d-e)**2))**2
            out+=w*(y-x)*pi/2*np.sin(pi*u)*(f-[f[0],m,m*m+2*li(q*q)])
    return out
def evaluate(a,b,n=160,m=72):
    with mp.workdps(48):
        base=basepiece(a,b,n)+basepiece(b,a,n)
        corr=compact(a,b,m)
        return base,corr
def runbase():
    rows=[]
    for a,b in [(5.6594117081556705,5.6594117081556705),(.1766968108291042,1.),(.42,.36),(3.,.2),(.009,.28)]:
        lo,q0=evaluate(a,b,78,42);hi,q=evaluate(a,b,160,72)
        ref=angular(a,b,104,R=35)
        rows.append(dict(a=a,b=b,base=hi.tolist(),compact=q.tolist(),L=abs(hi[0]-Lclosed(a,b)),
            shift=float(max(abs(hi+q-lo-q0))),check=float(max(abs(hi+q-ref)))))
    return rows
if __name__=='__main__':
    rows=runbase()
    for r in rows:print(r)
    (root/'results/v14base.json').write_text(json.dumps(dict(scope='4d angular FP, analytic full-cylinder term and compact correction',rows=rows),indent=1)+'\n')
