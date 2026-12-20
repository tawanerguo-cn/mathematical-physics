"""Minimal connected scheme. Finite integrated coefficients, excluding subtracted remainders."""
from v12angles import *
from v12pair import b,k,dq,dg,logz,conv,beta
from ibp_insertions import K
from multiprocessing import Pool
@lru_cache(None)
def algebra():
    tab=json.loads((root/'results/v12pair.json').read_text())
    y,z,w=A,B,H
    l=C*(y+z)+(2*F-C)*w;S=C+2*F
    J=l-3*F-beta/2
    d=2*dq+dg
    t=s.symbols('t0:5')
    hf=s.symbols('h0:3');ha=s.symbols('g0:3')
    def rho(j):return C*(y**j+z**j)+(2*F-C)*w**j
    I=pol(k*(sum(rho(i)*b**i/s.factorial(i) for i in range(5))+b*d))
    iv=[(-1)**i*I.coeff(b,i)for i in range(5)]
    q,ll=map(conv,logz(2,1,l))
    assert iv[0]==S and s.expand(iv[1]+J)==0
    def D(tag):return [s.sympify(x,locals={str(v):v for v in (A,B,H,F,C,f,Z,V)})for x in tab[tag]]+[0]
    rr=D('connected_R');rv=D('connected_V')
    for i in range(5):
        rr[i]-=sum(iv[j]*iv[i-j] for j in range(i+1))/2
        rv[i]+=sum(iv[j]*iv[i-j] for j in range(i-1))
    real=sum(rr[j]*t[4-j] for j in range(5))
    virt=sum(rv[j]*t[4-j] for j in range(5))+sum(iv[j]*(F*hf[2-j]+C*ha[2-j]) for j in range(3))
    def sigma(i):return (3*C/4+beta/4)*(y**i+z**i)+3*(2*F-C)*w**i/2
    d0=-rho(2)/2+sigma(1)+7*Z*S/2
    d1=rho(3)/6-sigma(2)/2-7*Z*J/2+V*S/3
    kk=conv(K)
    X=beta*d1/2+kk*d0+3*Z*(beta*J/4-kk*S/4)/2-7*V*beta*S/24
    compact=(X+(iv[2]**2-d0**2)/2)*t[0]+(d0+iv[2])*(F*hf[0]+C*ha[0])
    out=[]
    for v in (real,virt,compact):
        poly=s.Poly((F*v).expand().subs(Z**2,5*T/2),F,C,f)
        out.extend(poly.coeff_monomial(c)for c in colors)
    return s.lambdify((Z,V,T,A,B,H,*t,*hf,*ha),out,'mpmath',cse=True)
def angle(z):
    mp.dps=42
    r=pts('ibp_raw')[z];step=r['invsteps'][0]
    fn=algebra()
    total=[mp.zero]*18
    zz=mp.mpf(str(z));zz2,zz3,zz4=map(mp.zeta,[2,3,4])
    for i in range(-4*step,4*step+1):
        v=mp.mpf(i)/step;d=mp.exp(-mp.pi*mp.sinh(v))
        t=1/(1+d);u=d/(1+d)
        den=u+(1-zz)*t;y=u/den
        fac=mp.pi*mp.cosh(v)*t*u/step*t*t*y*y/(2*den)
        a=(1-zz)*t/den;h=zz*t*y
        for x,w,n in [(a,h,1),(h,a,2)]:
            m=-mp.log(x*u*w)
            M=[1,m,(m*m-zz2)/2,m**3/6-m*zz2/2-zz3/3,m**4/24-zz2*m*m/4-zz3*m/3+zz4/16]
            def fold(row,k):
                return [sum(q*M[j-i] for i,q in enumerate(row[:j+1])) for j in range(k)]
            tree=fold([x/u+u/x+2*w/(x*u),-x/u-u/x-2],5)
            ht,gt=one(x,u,w,check=False,second=True)
            val=fn(zz2,zz3,zz4,mp.log(x),mp.log(u),mp.log(w),*tree,*fold(ht,3),*fold(gt,3))
            for j,q in enumerate(val):total[j]+=n*fac*q
    real,virt,compact=[total[i:i+6] for i in (0,6,12)]
    delta=[a+c+mp.mpf(d)-t for a,c,d,t in zip(real,virt,r['operator_addition'],compact)]
    err=max(abs(t)/(1+abs(v))for t,v in zip(delta,compact))
    print(z,'error',mp.nstr(err,6),flush=True)
    assert err<mp.mpf('1.e-17')
    val=[mp.mpf(x)+y for x,y in zip(r['catani_finite'],compact)]
    return dict(real3=list(map(float,real)),virt3=list(map(float,virt)),three_body=list(map(float,val)),scaled=float(err))
if __name__=='__main__':
    algebra()
    keys=list(pts('v12angles'))
    with Pool(4) as pool:out=dict(zip(keys,pool.map(angle,keys)))
    (root/'results/v12finite.json').write_text(json.dumps(dict(colors=cols,scope='Minimal connected scheme, three-body only. Excludes plus/minus I4 and both subtracted remainders.',points=out),indent=1)+'\n')
