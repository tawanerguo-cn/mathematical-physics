"""C-weighted lower-body insertions in the same scheme as the open FFA."""
from v20cmmix import *
from v20pure import mul,cauchy,mp,moment
from v20mixcounter import DO
from v20mixsoft import powers
from v20mixface import angular as disk
from v20mix import tri
def Cauchy(b):
    def g(i):return mp.exp(mp.euler*i*b)*mp.gamma(1+i*b)
    def q(i,j):return moment(b,i,j)
    def mu(i,j):return q(i,j)-2*g(j)/j if j else -3*b/2
    f=mp.mpf('.5')
    gg=b*(mp.beta(2*b,2*b)-2*mp.beta(1+2*b,1+2*b)+mp.beta(2+2*b,2+2*b))
    dq=q(0,2)-g(2)
    dg=gg-g(2)
    A=4*g(f)*g(1+f)/3
    B=g(2)*g(-1-f)*g(1)*g(f)/(6*g(1+f)*g(-1)*g(-f))
    e=mu(0,2+f)-mu(f,2)
    joint=2*g(f)*A/g(2)*(mu(-f,2)-mu(0,1+f))+B*(mu(-2,2)-2*mu(0,0))+A*mu(-f,f)/2
    pair=g(2)*mu(-1,1)+8*g(f)*e/3
    z2,z3,z4=map(mp.zeta,(2,3,4))
    joint+=b**4*(-6*z4+3*z3-z2/2)/4
    return [-2*g(1)**2,-2*dq,-2*dg,4*dg*g(1)**2,16*g(f)*g(1+f)*e/3,
            2*dq*dg,2*(q(-1,1)*gg+joint-pair-2*g(1)*gg),
            2/g(2),A*(q(1+f,2)-q(0,2)),1-b/(1+b)+b/(2*(2+b))]

@lru_cache(None)
def hpltab():
    with mp.workdps(42):
        return tuple(np.array([str(e)for e in v],np.longdouble)for v in powers(75))
Z2,Z3,Z4=map(np.longdouble,('1.6449340668482264364724','1.2020569031595942854','1.0823232337111381915'))
def hpl(r):
    x=np.minimum(r,1/r);w=x/(1+x)
    A=[np.polynomial.polynomial.polyval(w,v)for v in hpltab()]
    t=np.log(r)
    a,b,c=A
    return [np.where(r<=1,k,v) for k,v in zip(A,[a-t*(t*t/6+Z2),-b-t**4/24-Z2*t*t/2-7*Z4/4,
          c+t**4/24-t*a-2*b-7*Z4/4+t*Z3])]
def exp(x):
    return [1,x,x*x/2,x**3/6,x**4/24]
def jet(a,b,c,A,B,L):
    if A.flat[0]>B.flat[0]:a,b,A,B=b,a,B,A
    R=a+b+c
    x=L+c*np.log(B)
    r=A/B;y=x+(b+c)*np.log(r)
    def p(h,t,k):
        z=exp(t)
        u,v,w=Z2*k(2)/2,-Z3*k(3)/3,Z4*k(4)/4
        z[4]+=z[2]*u+t*v+w+u*u/2
        z[3]+=t*u+v;z[2]+=u
        return [q*h for q in z]
    q=p(1/(a*(b+c)),x,lambda k:a**k+(b+c)**k)
    w=p(c/(R*b*(b+c)),y,lambda k:R**k+((-1)**k-1)*((b+c)**k-b**k-c**k))
    u,v,h=hpl(r)
    q[3]+=c*u
    q[4]+=c*((a+b-c)*h+(c-2*b)*v+(x+b*np.log(r))*u)
    return [x+y for x,y in zip(q,w)]

def shift(R):
    t=np.log(R);r=1/R;u=-r;L1=-np.log1p(r)
    x=np.minimum(r,1/r)
    L2=-np.polynomial.polynomial.polyval(x/(1+x),np.r_[0,1/np.arange(1,76,dtype=np.longdouble)**2])-np.log1p(x)**2/2
    L2=np.where(r>1,-Z2-t*t/2-L2,L2)
    L3,L4,L31=hpl(r)
    def I(m):
        s=(L1-sum(u**j/j for j in range(1,m+1)))/u**m
        w=np.minimum(r,.5)
        s=np.where(r<=.5,np.polynomial.polynomial.polyval(-w,np.r_[0,1/np.arange(1+m,76+m,dtype=np.longdouble)]),s)
        return L3/m-L2/(m*m)+(L1-s)/m**3
    x1,x2,x3=-(2*Z2-1.25),2*(2*Z3-1.125),-6*(2*Z4-1.0625)
    poly=((3*t*t+6*Z2)*x1-3*t*x2+x3)/6
    return poly-2*(L31+L4)+3*L3/2-I(1)-I(2)
def kmom(H,A,B):
    h,a,b=map(np.log,(H,A,B));k=(a+b)/2-h
    v1=jet(.5,1,.5,B,H,k+1.5*a)
    v2=jet(.5,1,.5,A,H,k+1.5*b)
    v3=jet(.5,.5,1,B,A,k+h)
    v=[x+y-z for x,y,z in zip(v1,v2,v3)]
    f=exp(h)
    w=[sum(v[j]*f[i-j]for j in range(i+1))for i in range(5)]
    p=[i+j-l-r for i,j,l,r in zip(exp(2*a+(b-h)/2),exp(2*b+(a-h)/2),exp((3*a+b)/2),exp((3*b+a)/2))]
    t=(shift(A/H)+shift(B/H))/2-shift(A/B)-shift(B/A)
    return v,w,p,[0,0,0,0,t]
def K(n):
    out=np.zeros((4,5),np.longdouble)
    for H,A,B,wt in simplex(n):
        out+=np.array([[(wt*x).sum()for x in row]for row in kmom(H,A,B)])
    return out.astype(float)
def agg(n=18,m=15,h=32):
    J=read(f'v20cmmix_four_{n}_32')
    GA0,GA1=np.asarray(J['GA'])
    GF0=np.asarray(J['GF'][0])
    SG=np.asarray(read(f'v20cmmix_insert_{m}_32')['Sg'])
    l,l1,l15,l2=map(L,[0,1,1.5,2])
    C1,C2,C3,C4,E,F,HH,I1,M,T=cauchy(Cauchy)
    d,o=DO()
    c,w,p,r=K(h)
    out=dict(negS_gamma=mul(C1,GA1),negS_g=-SG,OD_independent=-mul(C1,w),
        OD_corr_noJ=mul(l2,o-d),negPair_q=mul(C2,GA0),negPair_g=mul(C3,GF0),
        negPair_K=-mul(C2,c)+mul(M,p)+r,negPair_gluon=mul(l1,C4),
        negPair_quark=mul(l15,E),disjoint=mul(l,F),tri_overlap_noJ=mul(l,HH+mul(I1,d)),
        negTriR=-2*mul(l,tri()))
    ap=2*mul(mul(T,T),GA1)
    q=disk()
    tau=2**np.arange(5)*L(.5)
    rap=mul(q,mul(mul(T,T),tau))
    rr=mul(q,np.array(J['asym']))
    sums=np.sum(list(out.values()),axis=0)
    table=dict(**out,counter=sums,ap=ap,face=rr,face_ap=rap,
               resolved=rr-rap,match=sums+ap+rr-rap)
    result={k:x.tolist()for k,x in table.items()}
    result.update(n=n,m=m,h=h,K=[x.tolist()for x in (c,w,p,r)])
    return result

if __name__=='__main__':
    d=agg(*map(int,sys.argv[1:]))
    for i in ['counter','ap','face','face_ap','resolved','match']:print(i,d[i])
    save('v20cmmix_counter_{}_{}_{}'.format(d['n'],d['m'],d['h']),d)
