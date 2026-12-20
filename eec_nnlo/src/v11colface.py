"""All soft-dipole nested collinear limits. Exact polynomials on arbitrary kinematics."""
from v11col import *
H,J,K,x,u,t=s
X=x*(1-x);h=1-e
def compressed(r):
    p,E=clear(r)
    remaining=[]
    for d in E:
        m=mass(d)
        if not p%m:p=p/m
        else:remaining.append(d)
    return p,remaining
def take(p,E,i,j):
    k,l=[v for v in range(4) if v not in (i,j)]
    a=[o]*6
    for ij,z in [((i,j),t),((i,k),x*H),((j,k),(1-x)*H),((i,l),x*J+u),((j,l),(1-x)*J-u),((k,l),K)]:
        a[edge(*ij)]=z
    m=(1<<i)+(1<<j);n=E.count(m)
    assert n<=2
    if not n:return o,T.constant(1)
    F=prod((mass(v).compose(*a,e).subs({4:0,5:0})for v in E if v!=m),start=T.constant(1))
    p=p.compose(*a,e)
    y=p.subs({4:0,5:0})
    if n==1:return y,F
    assert not y and not p.derivative(4).subs({4:0,5:0})
    b=p.derivative(5).subs({4:0,5:0})
    c=p.derivative(4).derivative(4).subs({4:0,5:0})/2
    return b*h*H+c*2*X*J*K,F*h*H
def reduced(i,j):
    # Invariant order H=s(parent,k), J=s(parent,l), K=s(k,l)
    if i<2 and j>=2:S,A,B=H,J,K
    else:S,A,B=K,H,J
    return h*(2*S*(S+A+B)+h*(A*A+B*B)-2*e*A*B),A*B
def check(tab):
    out={}
    for name,r in tab.items():
        p,E=compressed(r)
        log(name,len(p),E)
        out[name]={}
        for i,j in pairs:
            n,d=take(p,E,i,j)
            if not n:continue
            a,b=reduced(i,j)
            g=n*b;f=d*a
            z=f.gcd(g);g=g/z;f=f/z
            k=f.leading_coefficient()
            out[name][str(i+1)+str(j+1)]=[str(g/k).replace("s23","x"),str(f/k).replace("s23","x")]
        log(name,out[name])
    return out
def softcheck(tab):
    # s14, s24, s34 carry the scaling parameter r.  Bare soft vectors.
    a,b,w,d,v,y=s
    t0=(1-e)*(2*a*(a+b+d)+(1-e)*(b*b+d*d)-2*e*b*d)
    cands={'M':(d,v*y),'N':(b,w*y),'F':(a,w*v),'A':(d*w+b*v-a*y,2*w*v*y)}
    sol={}
    for key,r in tab.items():
        p,E=compressed(r)
        k=min(sum(int(m[j])for j in (2,4,5))for m,q in p.terms())
        u=T.from_dict({m:q for m,q in p.terms() if sum(m[j]for j in (2,4,5))==k})
        m=[j for j in E if j in (9,10,12)]
        Q0=prod((mass(j)if j in m else mass(j).subs({2:0,4:0,5:0}) for j in E),start=T.constant(1))
        if key in cands:
            f,g=cands[key]
            assert k==len(m)-2 and u*g*b*d==Q0*f*t0,key
        else:assert k>len(m)-2,key
        sol[key]=k-len(m)
    return sol
