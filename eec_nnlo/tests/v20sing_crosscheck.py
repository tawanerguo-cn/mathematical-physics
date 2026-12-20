from v20sing_gcheck import rval
from v20sing_gsolve import *
from v20sing_cross import LF,vl
from v20four_k import unpack
from mpmath import mp
from singlet_born import numerator

def angular(t,k,z):
    d=load('cross_angular')
    V=g_values({i:rval(v,t,k,z)for i,v in enumerate(vl)},[s[2]for s,p,b in d],ctx.cap)
    L=[rval(h,t,k,z).log()for h in LF]
    l2=[R(1),rval(LF[-1],t,k,z).polylog(2),R(2).zeta()]
    beta=C(0)
    for (ll,c,w),p,b in d:
        h=C(rval(unpack(p,b),t,k,z)*l2[c])
        for l in ll:h*=L[l]
        beta+=h*V[tuple(w)]
    return beta
def condition(t,k,z):
    X=(1-k)/(1-z*k);q=z*X*k;x=t*X;y=t*k;g=z*x*y
    A=x-g;B=y-g;m=1-x-y+g;Z=m*g/(A*B)
    pre=t*(1-q)*(x*y)**2/(8*(1-z*k))
    ell=mp.log(A/m);ellb=mp.log(B/m)
    const=ell*ellb+(ell+ellb)*mp.log(Z)-mp.polylog(2,1-Z)
    def f(u):
        v0=u+Z-2*u*Z;w=2*mp.sqrt(u*(1-u)*Z*(1-Z))
        # Azimuthal average by partial fractions of Gs evaluated as written.
        # Avoid endpoint cancellation in the numerical check with extra precision.
        with mp.extradps(20+int(abs(mp.log10(u)))):
            a=A*u;b=g;c=A-a;e=m
            def num(v):
                d=B*v;f=B-d
                H=g+a+d;K=x+y-H
                return (numerator(a,b,c,d,e,f)-numerator(a,d,e,b,c,f)*K/(B+m)
                        -numerator(a,c,b,e,d,f)*H/(A+m)
                        +numerator(a,e,d,c,b,f)*H*K/((A+m)*(B+m)))/(a*B)
            h=-(g+a)/B;k=1+(x-a)/B
            z1=num(1)/((g+a+B)*(x-a))
            z2=num(h)/((1-h)*(x+y))
            z3=num(k)/((1-k)*(x+y))
            H=g+a+B*v0;K=x+y-H
            wc=B*w
            avg=(num(v0)/((1-v0)*H*K)-z1/(1-v0)-z2/H-z3/K+z1/abs(1-Z-u)
                      +z2/mp.sqrt(H*H-wc*wc)+z3/mp.sqrt(K*K-wc*wc))
        return avg*(const-2*ell*mp.log1p(-u)+2*mp.polylog(2,u))
    # no nodes at the exact pole of the conditional azimuth
    def smooth(s):
        # Cluster at the logarithmic u=1 endpoint without subtracting 1-Z twice.
        p=7
        v=s**p
        return p*s**(p-1)*(Z*f(1-Z*v)+(1-Z)*f((1-Z)*v))
    return pre*mp.quad(smooth,[0,1],method='gauss-legendre',maxdegree=6)
def check():
    mp.dps=40;ctx.dps=80;ctx.cap=100
    rows=[]
    for T,K,V in [('0.32','0.4','0.5'),('0.7','0.4','0.5'),('0.93','0.31','0.37')]:
        a=angular(*map(R,(T,K,V)))
        v=condition(*map(mp.mpf,(T,K,V)))
        b=mp.mpf(a.real.mid().str(50,radius=False))
        print(T,K,V,mp.nstr(v,19),mp.nstr(b,19),mp.nstr(abs(v-b),5),flush=True)
        rows.append(dict(t=T,k=K,z=V,direct=str(v),gpl=str(b),diff=float(abs(v-b))))
    return rows
if __name__=='__main__':
    rows=check()
    assert len(rows)==3 and max(r['diff']for r in rows)<1e-13
    (root/'results/v20sing_crosscheck.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf-8')


