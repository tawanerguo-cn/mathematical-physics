"""Independent checks of the angle-to-jet Mellin change of variables."""
from v20mellin import *
from v20cmoment import cterm
from v20contact import fp,ctx
from v20fast import jets,values,target_degree
from v20horn import rational_part,iterblocks
from math import factorial
import json,time
def close(x,y):return abs(x-y)/(1+abs(y))
def mid(x):return mp.mpf(x.mid().str(50,radius=False))
def check_nested(B,w,side,j,X,N=24,rev=False):
    U=mp.mpf('0.045');V=mp.mpf('0.00125')
    if rev:U,V=V,U/3
    u=[U*mp.expjpi(mp.mpf(2)*i/N)for i in range(N)]
    out=[]
    T=[(p,[mp.mpf(str(t))for t in reversed(q.coeffs())])for p,q in X.items()]
    for i in range(N):
        b=V*mp.expjpi(mp.mpf(2)*i/N)
        J=3+3*b;g=gamma_scale(B,b)/b**j
        A=[(p,mp.polyval(q,b))for p,q in T]
        for v in u:
            a=side+(1-2*side)*v
            val=mp.fsum(q*moment_term(p,B.slope,w,a,b)for p,q in A)
            out.append(val*g*mp.beta(2+b-a,J))
    return mp.re(mp.fsum(out)/N**2)
def inverse_check():
    b=mp.mpf('0.039');d=3+4*b
    checks=[]
    for sgn,a,m in [(1,2,3),(2,3,2),(-1,-3,2),(-2,-4,1)]:
        for R in ('0.27','1','2.13'):
            r=mp.mpf(R)
            lo,hi=(0,min(1,r**(mp.one/sgn)))if sgn>0 else (min(1,r**(mp.one/sgn)),1)
            def f(t):
                cutoff=max(mp.zero,1-t**sgn/r)
                return t**(a+3*b-1)*(-mp.log(t))**(m-1)*cutoff**(d-1)/factorial(m-1)
            v=mp.quad(f,[lo,hi]) if hi>lo else 0
            w=inv_term((a,)*m,(3,)*m,(sgn,)*m,b,r,d)
            checks.append(close(v,w))
    assert max(checks)<mp.mpf('2e-42')
    return dict(n=len(checks),maximum=mp.nstr(max(checks),8))
def c_check():
    b=mp.mpf('0.033');d=3+4*b;h=1+b
    out=[]
    for p,s,w in [(2,3,1),(-1,2,-1),(5,1,2),(-2,2,-2)]:
        v,e=cterm((p,),(s,),(w,),b,d,120,True)
        def f(t):
            x=t**w
            return 6*t**(p+s*b-h*w-1)*mp.beta(h+1,d)/x*mp.hyp2f1(1,h+1,h+d+1,-1/x)
        m=mp.quad(f,[0,1])
        assert abs(v-m)<e<mp.mpf('3e-36')
        out.append(dict(p=p,w=w,value=mp.nstr(m,18),difference=mp.nstr(abs(v-m),5),tail=mp.nstr(e,6)))
    return out
def run():
    mp.dps=55;ctx.dps=74;ctx.cap=18
    out=dict(inverse=inverse_check(),C=c_check())
    j,k,B,w=next(stream('UV',3,sector_ids=[4],term_ids=[0]))
    X=contract(B,0)
    assert any(p==2*v and v and s!=v for p,s,v in zip(B.a,B.slope,w))
    out['two_regulators']=[]
    for side,deg in ((0,0),(0,1),(1,1)):
        x=mid(fp(B,w,0,side,deg,coeffs=X))
        y=check_nested(B,w,side,deg,X)
        t=close(x,y)
        assert t<mp.mpf('1e-20'),(x,y,t)
        out['two_regulators'].append(dict(side=side,j=deg,jet=mp.nstr(x,25),difference=mp.nstr(t,6)))
    rev=check_nested(B,w,0,1,X,rev=True)
    assert abs(rev-mp.mpf(out["two_regulators"][1]["jet"]))>mp.mpf('1e-7')
    out['reversing_contours_side_0_j1']=mp.nstr(rev,25)
    out['rational']=[]
    for i in (0,3,18):
        u,v,T=next(iterblocks('UV',i,'1/2'))
        a=rational_part(T,2,1,True)
        b=rational_part(T,2,1,False)
        c=sum(jets(T,2,1))
        assert a.coeffs()==b.coeffs()==c.coeffs()
        info=dict(i=i,cone=u,row=v,rho=str(T.rho),jet=str(a),target='1e-10',
                  ordinary=target_degree(T,1.e-10,1,False),conformal=target_degree(T,1.e-10,1))
        out['rational'].append(info)
    print(out,flush=True)
    return out
if __name__=='__main__':
    import sys
    out=run()
    if '--save'in sys.argv:
        (results/'v20mchecks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
