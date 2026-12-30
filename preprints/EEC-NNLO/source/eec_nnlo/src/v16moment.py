"""Independent first moment of coupled master, not the full five-parton moment."""
from v16linked import *
from scipy.special import digamma,polygamma,spence
from v16group import blocks
def fold(a):
    P=mp.taylor(lambda b:pref(1+b)/(2+2*b),0,2)
    return np.convolve(a,np.array(P,float))[:3]
def sumrule(n):
    j=np.arange(n,dtype=float);i=j+1;a=j+2
    Z=np.pi**2/6
    H=digamma(a)-digamma(1);H2=Z-polygamma(1,a)
    m=i*(1-H);mm=i*((1-H)**2+1-H2);li=i*(H2-i**(-2))-H+1/i
    def logs(A,B,s,t):
        p=digamma(A)-digamma(A+B);q=digamma(B)-digamma(A+B)
        U=polygamma(1,A);V=polygamma(1,B);T=polygamma(1,A+B)
        return np.array([p,s*p+t*q,U-T,s*U-(s+t)*T,s*s*U+t*t*V-(s+t)**2*T])
    L,S,X,Y,W=logs(a,3,2,4)+logs(i,2,1,1)
    LL=L*L+X;LS=L*S+Y;SS=S*S+W
    v=np.array([i,i*(L-1+S)-3*m,i*(2.5-Z+LL/2-L+LS-S+SS/2)-li+(-3*L+3-3*S)*m+4*mm+H/2+L*i*j/4])
    return fold((12*v/(i*(i+1)*a*(a+1)*(a+2))).sum(1))
def independent(n):
    # two Gauss rules in z and rho applied before series expansion
    y,w=roots_legendre(n)
    z=(1+y)/2
    z=z*z*(3-2*z)
    w=w*.75*(1-y**2)
    r=z[:,None];t=z*r;a=1-t
    L=np.log(t);M=np.log1p(-t);s=np.log(z*(1-z)*r*r*(1-r)**4/a**2)
    G=spence(1/t)
    A=-M/t;B=L/t
    terms=np.array([1/t,A+B-1/t,(3-np.pi**2/3-G)/t-A-B-(1/t+a*M/t**2-L/a)/2])
    terms[2]+=terms[1]*s+terms[0]*s*s/2
    terms[1]+=terms[0]*s
    return fold(np.sum(terms*r**2*(1-r)**2/a**2*6*z*(1-z)*w[:,None]*w,axis=(1,2)))
def run():
    mp.dps=30
    a=sumrule(20000);b=sumrule(150000)
    u=np.array([independent(k)for k in [80,180,400]])
    print('master',b,'delta',b-a,'direct-minus-master',u-b)
    assert abs(b[0]-float(mp.pi**2/4-19/mp.mpf(8)))<2e-15
    assert max(abs(u[-1]-b))<1e-7
    def weighted(row):
        out={}
        for c,k,E,N in row:
            if E!=(5,6) or k>2:continue
            v=N.to_dict()[(0,)*10]
            out.setdefault(c,np.zeros(3))[k:]+=float(int(v.numerator)/int(v.denominator))*b[:3-k]*np.array([1,-1,1])[:3-k]
        return {k:x.tolist()for k,x in out.items()}
    (root/'results/v16moment.json').write_text(json.dumps(dict(master_b=b.tolist(),direct_b=u.tolist(),short_b=a.tolist(),coupled_only_eps=weighted(blocks()),scope='6z(1-z), Born, reduced E=(5,6) only. Do not add to complete color or cut.'),indent=1)+'\n')
if __name__=='__main__':run()
