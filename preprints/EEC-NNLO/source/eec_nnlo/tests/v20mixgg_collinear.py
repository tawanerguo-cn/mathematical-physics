"""Pointwise t=beta=0 test in the projected q,gamma,P recoil frame."""
from v20mixgg import ROOT,json,np,local
from math import pi,sqrt,sin,cos,asin,expm1,log,log1p

def chart(r,z,odd):
    # Parent directions, energy share p, and i/(i+j) = x.
    w,p,x=r
    M=(1-w)/(1-z)
    a=expm1((1-p)*log(M))/w
    if odd:
        A=1/(1+(1-x)*a*w);B=1/(1+(1-x)*a*(1-w))
        n=A*w+B*(1-w)
        v=A*w/n
        Z=v*(A+B-A*B)/(1-2*sqrt((1-A)*(1-B)*v*(1-v)))
        width=max(1-A,1-B)
        ai=x*a*n
    else:
        width=(1-x)*a/(1+(1-x)*a)
        v=w/(1-width+width*w)
        ai=x*a*(1-width)
        Z=v
    q=1-log1p(ai*v)/log((1-Z)/(1-z))
    return np.array([v,q,width])
def f(r,z,odd):
    w,p,l=r
    assert 0<w<1 and 0<p<1 and 0<l<1
    s=(2 if w>.5 else 0)+odd
    m=min(2*w,2*(1-w))
    a=np.array([[1e-36,l,.35,m,2*asin(sqrt(p))/pi,i,.37]for i in (0,.25)])
    v=local(a,z)
    return v[:,4+s,0].mean()/(pi*sqrt(p*(1-p))*(m/2))
def check(z,odd):
    rng=np.random.default_rng(313017+odd)
    eps=1e-5
    errors=[]
    for _ in range(24):
        r=rng.uniform(.12,.87,3);r[0]*=z
        a=chart(r,z,odd)
        J=[]
        for q in np.eye(3)*eps:
            J.append((chart(r-2*q,z,odd)-8*chart(r-q,z,odd)+8*chart(r+q,z,odd)-chart(r+2*q,z,odd))/(12*eps))
        x=r[2]
        expected=f([r[0],r[1],1e-36],z,odd)*(1-x+x*x)**2/(1-x)
        found=f(a,z,odd)*abs(np.linalg.det(J))/a[2]
        errors.append(abs(found/expected-1))
    assert max(errors)<2e-7,(z,odd,max(errors))
    return max(errors)
if __name__=='__main__':
    q={str(z):[check(z,h)for h in (0,1)]for z in (.25,.5,.75)}
    print(q)
    (ROOT/'results/v20mixgg_collinear.json').write_text(json.dumps(q,indent=1,allow_nan=False)+'\n',encoding='utf8')
