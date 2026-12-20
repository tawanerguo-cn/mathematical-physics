"""Rational reconstruction of the PP-averaged four-body interference invariants."""
from poly_v3 import blocks,ctx
import sympy as f
import time
a,b,u,La,Lb,Ls,Lu,C,Ra,Rb=f.symbols('a b u La Lb Ls Lu C Ra Rb')
s=1-a-b+u
D=(1-s-u)**2-4*s*u
Z=-(s*(1-s+u)*C+(1-s-u)*Lu+2*s*Ls)/D
X=-(u*(1-u+s)*C+(1-s-u)*Ls+2*u*Lu)/D
XZ=-(2*u*(1+s-u)*Z+s*(1+u-s)*X-s*u*C+u*Lu+s+u-1)/(2*D)
ZZ=-(3*s*(1-s+u)*Z+s*s*C+(1-u)*Lu-2*s)/(2*D)
XX=-(3*u*(1-u+s)*X+u*u*C+(1-s)*Ls-2*u)/(2*D)
Cs=(u*Z+s*X)/2
def primitive():
    w={'one':f.Integer(1),'log(s12**(-1)*s1234)':-Ls,'log(s34**(-1)*s1234)':-Lu,
       'log(s134**(-1)*s1234)':-La,'log(s234**(-1)*s1234)':-Lb,
       'lc0(p12,p34)':C,'lc1(p12,p34)':Z,'lc1(p34,p12)':X,'lc2(p12,p34)':XZ,'lc3(p12,p34)':ZZ,'lc3(p34,p12)':XX}
    for i,j,h,m in [('1','2',a,b),('2','1',b,a)]:
        lm={a:La,b:Lb}[m]
        for v,t,L,T,g in [(u,h,Lu,{a:La,b:Lb}[h],'p34'),(m,1,lm,0,'p'+j+'34')]:
            l=(T-L)/(t-v)
            w['lc1(p%s,%s)'%(i,g)]=l
            w['lc2(p%s,%s)'%(i,g)]=(1-v*l)/(t-v)
        D0={a:Ra,b:Rb}[m]
        D1=-m/(a*b-u)*(D0+(a+b-2*u/m)*C/2)
        D2=-m/6/(a*b-u)*(s*m*D1+(a+b-2*u/m)*Cs-s*Ls/2-m*lm+u*Lu/2)
        T=2*(3*D2+Cs)/m
        for k,val in {'0':D0,'1':-D1-C,'21':-T-Z,
                      '22':((1-m)*T-m*(lm-Lu)/(m-u)+Z)/s,
                      '24':((u-m)*T+m*lm/(1-m)+u*Z)/s}.items():
            w['ld%s(p%s,p%s,p34)'%(k,i,j)]=val
    return w

def avg(p):
    U,V,W,Y,H,N=ctx(4).gens()
    q=p.compose(1+N-U-H,V,U-N-V,Y,H-N-Y,N)
    M={(0,0):1,(1,0):(a-u)/2,(0,1):(b-u)/2,(2,0):(a-u)**2/3,(0,2):(b-u)**2/3,(1,1):(a-u)*(b-u)/3-u*s/6}
    return f.expand(sum(int(c)*a**int(i)*b**int(j)*u**int(k)*M[int(x),int(y)] for (i,x,_,y,j,k),c in q.terms()))
def calc():
    w=primitive();vec=[La,Lb,Ls,Lu,C,Ra,Rb];zz=dict.fromkeys(vec,0)
    ans={v:0 for v in [1,*vec]}
    for lab,i,j,p in blocks():
        c=avg(p)/(a**i*b**j)
        for v in ans:
            y=w[lab].xreplace(zz) if v==1 else f.diff(w[lab],v)
            if y:
                q=c*y
                ans[v]+=q
    h=(a*b-u)*(a**-2+b**-2)+2*(1+u)*s/(a*b)
    sw={a:b,b:a,La:Lb,Lb:La,Ra:Rb,Rb:Ra}
    out={}
    for v in ans:
        val=ans[v]+ans[sw.get(v,v)].xreplace(sw)
        g=f.cancel(f.together(val/(16*u)+2*h*{1:16,Lu:3,Ls:-3}.get(v,0)/3))
        out[str(v)]=f.factor(g)
        print(v,len(str(g)),f.factor(f.denom(g)),flush=True)
    return out
if __name__=='__main__':
    from pathlib import Path
    import json
    out=calc()
    (Path(__file__).resolve().parents[1]/'results/v20ab_hsym.json').write_text(json.dumps({k:str(v) for k,v in out.items()},indent=2)+'\n',encoding='utf-8')
