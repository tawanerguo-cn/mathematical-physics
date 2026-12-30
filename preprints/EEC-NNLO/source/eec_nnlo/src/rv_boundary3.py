"""Exact integrated decay limit of u H/16 at fixed A,B. The derivative of C0 stays formal."""
from poly_v3 import blocks,ctx
import sympy as f
import time
a,b,u,La,Lb,Ls,Lu,Li,Ra,Rb,eta=f.symbols('a b u La Lb Ls Lu Li Ra Rb eta')
r=1-a-b; s=r+u; ls=Ls+u/r; d=a+b
log={a:La,b:Lb}
# R(r,h)=log(r)log(h)+Li2(1-h)+Li2(1-r)-pi^2/6
C=(2*Li+Ls*Lu)/d+eta*u
D=(1-s-u)**2-4*s*u
Z=-(s*(1-s+u)*C+(1-s-u)*Lu+2*s*ls)/D
X=-(u*(1-u+s)*C+(1-s-u)*ls+2*u*Lu)/D
XZ=-(2*u*(1+s-u)*Z+s*(1+u-s)*X-s*u*C+u*Lu+s+u-1)/(2*D)
ZZ=-(3*s*(1-s+u)*Z+s*s*C+(1-u)*Lu-2*s)/(2*D)
XX=-(3*u*(1-u+s)*X+u*u*C+(1-s)*ls-2*u)/(2*D)
Cs=(u*Z+s*X)/2
def primitive():
    w={'one':f.Integer(1),'log(s12**(-1)*s1234)':-ls,'log(s34**(-1)*s1234)':-Lu,
       'log(s134**(-1)*s1234)':-La,'log(s234**(-1)*s1234)':-Lb,
       'lc0(p12,p34)':C,'lc1(p12,p34)':Z,'lc1(p34,p12)':X,'lc2(p12,p34)':XZ,'lc3(p12,p34)':ZZ,'lc3(p34,p12)':XX}
    for i,j,h,m in [('1','2',a,b),('2','1',b,a)]:
        for v,t,L,T,g in [(u,h,Lu,log[h],'p34'),(m,1,log[m],0,'p'+j+'34')]:
            l=(T-L)/(t-v)
            w['lc1(p%s,%s)'%(i,g)]=l
            w['lc2(p%s,%s)'%(i,g)]=(1-v*l)/(t-v)
        D0={a:Ra,b:Rb}[m]-Li-Ls*Lu/2-u/m*(Lu-log[m]-1)+u/r*(log[m]-Lu/2)
        D1=-m/(a*b-u)*(D0+(d-2*u/m)*C/2)
        D2=-m/6/(a*b-u)*(s*m*D1+(d-2*u/m)*Cs-s*ls/2-m*log[m]+u*Lu/2)
        T=2*(3*D2+Cs)/m
        for k,val in {'0':D0,'1':-D1-C,'21':-T-Z,
                      '22':((1-m)*T-m*(log[m]-Lu)/(m-u)+Z)/s,
                      '24':((u-m)*T+m*log[m]/(1-m)+u*Z)/s}.items():
            w['ld%s(p%s,p%s,p34)'%(k,i,j)]=val
    return w

def avg(p):
    U,V,W,Y,H,N=ctx(4).gens()
    q=p.compose(1+N-U-H,V,U-N-V,Y,H-N-Y,N)
    M={(0,0):1,(1,0):(a-u)/2,(0,1):(b-u)/2,(2,0):(a-u)**2/3,(0,2):(b-u)**2/3,(1,1):(a-u)*(b-u)/3-u*s/6}
    return f.expand(sum(int(c)*a**int(i)*b**int(j)*u**int(k)*M[int(x),int(y)] for (i,x,_,y,j,k),c in q.terms() if k<=1))
def calc():
    w=primitive();v=0
    for lab,i,j,p in blocks():
        c=avg(p)/(a**i*b**j)
        v+=f.diff(c*w[lab],u).subs(u,0)
    return v
def half(x,y,L,R):
    return r/(r+x)+(r+y)/x+L*(4*r**2+2*r*x+4*r*y+x*y)/(r+y)**2-2*(r**2+(r+x)**2)/(x*y)*R
def run():
    t=time.time()
    v=calc()
    w=v.xreplace({a:b,b:a,La:Lb,Lb:La,Ra:Rb,Rb:Ra})
    T=((r+a)**2+(r+b)**2)/(a*b)
    want=half(a,b,La,Rb)+half(b,a,Lb,Ra)-2*(a*a+b*b)/(a*b*d)+4*Ls*(r*r/d**2+2*r/d)-3*Ls*T
    diff=(v+w)*f.Rational(3,32)+(16+3*(Lu-Ls))*T-want
    print('combined',time.time()-t,flush=True)
    h=f.together(diff).as_numer_denom()[0]
    print('denominator cleared',time.time()-t,flush=True)
    p=f.Poly(h,a,b,La,Lb,Ls,Lu,Li,Ra,Rb,eta)
    print('zero',p.is_zero,'elapsed',time.time()-t,flush=True)
    if not p.is_zero:print(str(f.factor(p.as_expr()))[:720])
    assert p.is_zero
if __name__=='__main__':run()
