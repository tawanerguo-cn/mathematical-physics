"""Analytic azimuth with one common rational IR regulator in the three charts."""
from v20virt_az import *
from flint import acb as C,acb_series as CJ
from v20sing_fphi import direct_li
from v20virt_blocks import root
import json
def regulator(D,delta,power=4,aux=0):
    # R4 = 2 / (sum_l sum_{i<j, i,j!=l} s_ij/(s_il s_jl) + 4 sum_ij 1/s_ij).
    den=Line()
    S={k:Line(D[k])for k in pairs}
    for v in S.values():den+=4/v
    for i in '1234':
        for a,c in combinations(name(set('1234')-{i}),2):
            den+=S[a+c]/S[name(i+a)]/S[name(i+c)]
    p,q=den.v[const]
    if not delta:p,q=one,one
    else:p,q=2*q,2*q+rat(delta)*p
    if aux:
        E={i:sum((D[j]for j in pairs if i in j),P())for i in '1234'}
        for i,j in pairs:
            h=E[i]*E[j]-D[i+j]
            p*=1-(1-h)**aux
        for A in ('12','13','14'):
            v,e=D[A],D[name(set('1234')-set(A))]
            g=(1-v-e)**2-4*v*e
            p*=1-(1-g)**aux
    return p**power,q**power

def cli(z):
    return C(z[0]).polylog(2)-((1-z).log()*z.derivative()/z).integral()
def cmean(A,tag,p):
    # p not real. The square root is chosen by |s|<1.
    t=(CJ([p,1])-A.mu)/A.sr
    H=(t*t-1).sqrt()
    if abs(t[0]+H[0])<1:H=-H
    s=(t+H).inv()
    assert abs(s[0])<1
    f=-H.inv()/A.sr
    if len(tag)==1:return f*A.tri[tag[0]]
    def logarg(k):
        a,b=[x.sqrt()for x in A.ends[k]]
        return 2*(((1+s)*a+(1-s)*b)/2).log(),(b-a)/(a+b)
    if tag[0]=='L':return f*logarg(tag[1])[0]
    if tag[0]=='P':
        a,u=logarg(tag[1]);b,v=logarg(tag[2])
        i=(u-s)/(1-s*u);j=(v-s)/(1-s*v)
        return f*(a*b+2*(cli(i*j)-cli(-s*i)-cli(-s*j)+cli(s*s)))
    assert tag[0]=='D'
    a,b=A.ends[tag[1]];c,d=A.ends[tag[2]]
    if (b*c-a*d).contains(0):return f*direct_li(1-a/c)
    h0=(d/c).sqrt();h1=(b/a).sqrt()
    w=(1+s)/(1-s)
    def I(g):
        # Integral of log((h+w)/(h0+w)) dh/(h-g). For nonreal w no
        # branch cut of the principal logarithm or Li2 is crossed.
        return (((w+g)/(w+h0)).log()*((h1-g)/(h0-g)).log()
            +cli((g-h0)/(w+g))-cli((g-h1)/(w+g)))
    H=-cli((h0-h1)/(h0+w))+I(-h0)
    if not (a-c).contains(0):
        D=((b-d)/(a-c)).sqrt()
        H-=I(D)+I(-D)
    return f*(direct_li(1-a/c)-2*H)

def translation(p,z,n):
    a=p.coeffs()
    a=[C(v)for v in a]
    out=[]
    for i in range(n):
        val=C(0)
        for k in range(len(a)-1,i-1,-1):val=val*z+a[k]*comb(k,i)
        out.append(val)
    return out
def integrate(D,mu,rr,scale,ch,table,delta='1/100',power=4,aux=0):
    p,q=regulator(D,delta,power,aux)
    A=Average(D,mu,rr,ch)
    A.poisson=A._poisson
    cache={}
    def jet(tag,f,n):
        t=tuple(f.coeffs())
        key=(tag,t,n)
        if key in cache:return cache[key]
        vals=[]
        for z,m in f.complex_roots():
            assert m==1
            if z.imag==0:
                h=A._mean(tag,z.real)
                h=CJ(h.coeffs())
            else:h=cmean(A,tag,z)
            vals.append((z,h))
        cache[key]=vals
        return vals
    forms=[]
    cap=4
    for index,row in enumerate(table):
        for tag,h in row.items():
            for a,b in h.v.values():
                N=a*p;M=b*q
                d=N.gcd(M)
                N//=d;M//=d
                pol,rem=divmod(N,M)
                facts=M.factor()[1]if rem else []
                cap=max([cap,pol.degree()+2]+[k+2 for f,k in facts])
                forms.append((index,tag,pol,rem,M,facts))
    ctx.cap=cap
    out=[C(0)]*6
    for i,tag,pol,rem,M,facts in forms:
        if pol:
            out[i]+=sum((w*A.moment(tag,None,n)for n,w in enumerate(pol.coeffs())if w),R(0))
        for f,n in facts:
            for z,h in jet(tag,f,n):
                u=CJ(translation(rem,z,n))
                v=CJ(translation(M,z,2*n)[n:])
                out[i]+=(u*h/v)[n-1]
    assert all(v.is_finite()and v.imag.contains(0)for v in out),out
    return [v.real/R(scale).sqrt()for v in out],len(cache),cap

def sample(ch,z,t,w,y,dps=88,delta='1/100',power=4,aux=0):
    ctx.dps=dps
    D,mu,rr,weight,scale=setup(ch,z,t,w,y)
    table=rational(D,ch,weight)
    return integrate(D,mu,rr,scale,ch,table,delta,power,aux)
if __name__=='__main__':
    for ch in ('13','12'):
        print(ch,sample(ch,'.37','.61','.29','.49'),flush=True)
