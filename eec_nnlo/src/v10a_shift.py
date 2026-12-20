"""A null-rotation lift for the K,l collinear angular subtraction at fixed original cut."""
from v10a import ROOT,json,np,ct,lib
from v9a_poles import SD,minimum,centre,combine,s
from v8b_az import DAK
from v6ab_probe import inspect
from math import cos,sin,sqrt,pi

def make(h,phi=0.,theta0=None):
    M=.52;S=M*M;b=S-h;x=.43
    I=np.array([0.,0.,1.,1.])*(b/(2*M))
    K0=np.array([0.,0.,-1.,1.])*(x*M/2)
    P=np.array([0.,0.,0.,M])
    delta=np.array([cos(phi),sin(phi),0.,0.])*sqrt(h*x*(1-x))
    K=K0+delta+I*(h*(1-x)/b)
    ell=P-I-K
    t=.28;X=.56
    A,B,C=DAK(t*X,(1-t)*X,1-X)
    H=A*t+C*(1-t);u=B*t*X+C*(1-X)
    v=X*sqrt(s(I,K0)*H*(1-H))*np.array([cos(.63),sin(.63),0.,0.])
    j=X*((1-H)*I+H*K0)+v
    i=(1-X*(1-t)-u)*I+u*K0-v*((B-C)/(A-C))
    k=I+K0-i-j
    def lift(y):
        r=s(I,y)/s(I,K0)
        return y+r*(K-K0)-I*(s(y,delta)/s(I,K0))
    i,j,k=map(lift,[i,j,k])
    T=j[2]/j[3] if theta0 is None else theta0
    r=np.array([sqrt(1-T*T)*cos(1.15),sqrt(1-T*T)*sin(1.15),T,1.])*(1-S)/(2*M)
    return np.array([i,r,j,k,ell]),T

def shift(p,angle):
    i,r,j,k,l=p;I,K=combine(i,j,k)
    a=I[:3]/I[3]
    K2=K.copy()
    K2[:3]=a*(a@K[:3])*(1-cos(angle))+K[:3]*cos(angle)+np.cross(a,K[:3])*sin(angle)
    d=K2-K
    alpha=s(K,K2)/s(I,K)
    v=d-alpha*I
    def R(y):
        return y+(d*s(I,y)-I*s(y,v))/s(I,K)
    return np.array([R(i),r,R(j),R(k),l-d])

def harmonic(p):
    i,r,j,k,l=p;I,K=combine(i,j,k);P=I+K+l
    h=K[3]*l[3]*np.sum((K[:3]/K[3]-l[:3]/l[3])**2);a=s(I,r);b=s(I,P);S=s(P,P)/2
    x=s(I,K)/b
    # transverse phase in P frame or the invariant expression
    e=r-a/b*P;v=K/s(I,K)-l/s(I,l)
    d=K[:3]-I[:3]*(I[:3]@K[:3])/(I[:3]@I[:3])
    w=r[:3]-I[:3]*(I[:3]@r[:3])/(I[:3]@I[:3])
    a2=2*(d@w)**2/((w@w)*(d@d))-1
    val=SD(i,j,k)*a*a*x*(1-x)/(2*(a+S)*(1-S)*(1-a))
    return val*a2/h

def path():
    rows=[]
    for power in range(4,15,2):
        h=10.**(-power);p,T=make(h);q=centre(p)
        p2=shift(p,pi/2)
        # The original pre-cut v6 callback. Use the independent quadruple A5 as final.
        u=np.array(q,np.longdouble)
        v=np.zeros(8,np.longdouble)
        lib(16,0).probe(ct.c_void_p(u.ctypes.data),ct.c_void_p(v.ctypes.data))
        raw=v[0]
        d=harmonic(p)
        r=abs(float((d+harmonic(p2))/d))
        rows.append(dict(h=h,minimum=float(minimum(p)),paired_minimum=float(minimum(p2)),hF=float(h*raw),hU=float(h*d),
            h_residual=float(h*(raw+d)),angle_error=r,roundtrip=float(np.max(abs(shift(p2,-pi/2)-p)))))
    return rows
def masks():
    signed=[];veto=0;yes=0
    for h in [.01,.001,.0001,.00001]:
        for t in range(30):
            p,T=make(h,t*.31)
            q=shift(p,pi/2)
            p2=shift(q,-pi/2)
            for cut in (min(minimum(p),minimum(q))*.9,(minimum(p)+minimum(q))/2):
                a=min(minimum(p),minimum(q))>cut
                b=min(minimum(q),minimum(p2))>cut
                assert a==b
                signed.append(abs((a*harmonic(p)+b*harmonic(q))/(1+abs(harmonic(p)))))
                yes+=int(a);veto+=int(not a)
    return dict(error=float(max(signed)),yes=yes,veto=veto)
if __name__=='__main__':
    q=dict(path=path(),masks=masks())
    print(q)
    (ROOT/'results/v10a_shift.json').write_text(json.dumps(q,indent=1)+'\n')
