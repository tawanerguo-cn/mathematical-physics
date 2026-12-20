"""The universal, simultaneous minus ordered qgg corner in the row projection."""
from v20cmpure import *
from v20cmpure_terms import insertion
from v20pure import mp,moment,mul,cauchy,read
def mapping(n,q=4,dual=True):
    u,w=gauss(n);v=1-u
    m=u.astype(np.longdouble);t=v.astype(np.longdouble)
    if not dual:return m**q,1-m**q,w*q*m**(q-1)
    a=m**q;b=t**q
    return a/(a+b),b/(a+b),w*q*(m*t)**(q-1)/(a+b)**2

def angular(n=40,pow=4):
    p,p1,wp=[v[:,None]for v in mapping(n,pow)]
    R,_,wr=mapping(n,pow)
    l=R/(1+p)
    y=p*l;z=1-l;x=p1*l;m=1-y
    lm=l*m;yz=y*z;h=p1/m;k=yz/lm
    a=x*m/l+l*l;b=x*l/m+m*m
    c=x*yz/l**2;d=x*yz/m**2
    D=(y-z)*(y+z-2)*(yz+2*x)/lm**2
    B=D*(m-l)
    J=2*l*wp*wr/(1+p)
    # Difference integral at nu=0 with the remaining angular coordinate
    # integrated analytically. log1p is used where k is small.
    logh=np.where(k<.5,np.log1p(-np.minimum(k,.5)),np.log(h))
    fixed=J*((-(a+b-c-d)*logh+(c+d)*(1-k/h))/yz + D*np.log(m/l))
    d0=fixed.sum()
    acc0=acc1=np.longdouble(0)
    X,Y,W=mapping(n,pow)
    for v,w,ww in zip(X,Y,W):
        f=np.sqrt(h+k*v*v)
        e=4/(lm*f*(1+f))
        for T,U in [(w/2,(1+v)/2),((1+v)/2,w/2)]:
            r=m*U+l*T
            F=J*(e*(a*U+b*T-(c*U**2+d*T**2)*(1+f+f*f)/(f*f))+
                       x*(l**-2+m**-2)+B/r)
            acc0+=ww*F.sum()/2
            acc1+=ww*(F*np.log(yz*T*U*lm/r**2)).sum()/2
    return np.array([d0,acc0,acc1],dtype=float)
def universal(nu):
    b=nu
    g1=mp.exp(mp.euler*b)*mp.gamma(1+b)
    g2=mp.exp(2*mp.euler*b)*mp.gamma(1+2*b)
    Y=g1*g1/g2
    Q=moment(b,0,1);R=moment(b,1,1)
    return 2*(Q-1),-Y*Q*R+2*Y*Y-(R-2*Y)**2
def assemble(J,source='v20cmmix'):
    A,B=cauchy(universal)
    B[3:]+=np.array(J)/2
    L=read('v20cmmix')['L'][2]
    G=read(source)['GF'][1]
    R=mul(A,G)+mul(B,L)
    sub=insertion(source)[0]
    return dict(angular=J,Q= A.tolist(),D=B.tolist(),real=R.tolist(),insert=sub.tolist(),
                after=(R+sub).tolist())
if __name__=='__main__':
    import sys
    for s in sys.argv[1:]:
        n=int(s)
        R=angular(n)
        d=assemble(R[1:].tolist())
        print(n,R.tolist(),d['after'],flush=True)
        save('tri_'+s,dict(n=n,check=R[0],**d))

