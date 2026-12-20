"""Exact rational tests on the entire raw E=7 input, with marked detector weights."""
from v20rfguard import guard
from v20rfourp_sum import *
from math import prod
def evaluate(a,B):return a.u(B)/a.v(B)
def monomial(p,V):
    return prod((x**k for x,k in zip(V,p)if k),start=Q(1))
def at_point(i,c,B,t,u,w,z):
    # Average the numerator under (w,z) -> (1-w,1-z). The detector
    # multipliers are formal labels transported by this involution.
    U=1-t*u
    jac=t*(1-t)/U**2
    omega=U/(1-t)
    a=defaultdict(Q);d=defaultdict(Q)
    T=[read(i,c,j) for j in range(3)]
    tables=[raw(c,i,h) for h in range(3)]
    for W,Z,tags in ((w,z,(17,29,37)),(1-w,1-z,(17,37,29))):
        r=t*(1-u)/U
        x=(1-r)*W;y=1-r-x
        p=1-t;f=t*Z;q=t-f
        delta=4*u*(1-u)*W*(1-W)
        sin2=1-(Z-u-W+2*u*W)**2/delta
        gram=(f*x-p*r-q*y)**2-4*p*q*r*y
        assert gram<0 and gram==-(t*(1-t)/U)**2*delta*sin2
        X,Y,R=(x,y,r) if i==1 else (r,y,x)
        P0,Q0,F0=(p,q,f)if i==1 else(f,q,p)
        initial=(P0,Q0,F0,X,Y,R,1-X,1-Y,1-R,1/gram)
        # Keep every distinct scalar integral and its Gram sector separate.
        for det,H in enumerate(tables):
            tag=tags[2-det if i==1 else det]
            pre=tag*jac*(Y*R,X*R,X*Y)[det]
            for pow0,nu,eta,A,val in H:
                a[tuple(nu),eta,A,pow0[-1]]+=pre*evaluate(val,B)*monomial(pow0,initial)
        for j,H in enumerate(T):
            V=(t,1-t,u,1-u,U,W,1-W,omega-W,Z,1-Z,-1/(4*W*(1-W)*sin2))
            for (power,l,k,v,f0,q0,g,nu,e,A),val in H.items():
                d[nu,e,A,g]+=tags[j]*evaluate(val,B)*monomial(power+(l,k,v,f0,q0,g),V)
    keys=set(a)|set(d)
    for key in keys:
        assert a[key]==d[key],(i,c,key,B,a[key]-d[key])
    return dict(i=i,color=c,raw=sum(map(len,tables)),records=sum(map(len,T)),marked_groups=len(keys))
def main():
    guard(900)
    B,t,u,w,z=Q(17,79),Q(7,13),Q(2,7),Q(3,11),Q(4,9)
    data=[]
    for i in (1,2):
        for c in colors:
            r=at_point(i,c,B,t,u,w,z);data.append(r)
            print(r,flush=True)
    save(results/'v20rfourp_map.json',dict(source_sha256=digest(Path(raw.__wrapped__.__code__.co_filename)),
        input_sha256=digest(srcfile),point=list(map(str,(B,t,u,w,z))),detector_tags=[17,29,37],
        groups=data,exact=True))
if __name__=='__main__':main()
