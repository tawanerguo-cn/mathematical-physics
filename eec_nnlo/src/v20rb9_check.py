"""Independent interior quadrature and pointwise identities for the opposite and common spectators."""
import json
from scipy.integrate import dblquad,quad
from scipy.special import beta,hyp2f1
from v20rb9_pair import system,reduction,C,half,ctx,root
from v20rb9_281 import source281,powered281,data

def test448():
    ctx.prec=480
    h=C('1.043')
    b=system(h,165)
    F,I,A=reduction(h)
    rows=[]
    for g,p in [(15,4),(10,4),(6,3),(2,1),(3,0)]:
        H=1.043+g;P=3.086+p
        x=L=.5
        def inner(u,v):
            S=1+u+v;C0=S*L+u*v;A=u+L;B=v+L
            return S**(-H)*C0**(2-P)/((P-1)*A*B)*hyp2f1(1,1,P,x*u*v/(S*A*B))
        q,e=dblquad(inner,0,float('inf'),0,float('inf'),epsabs=1e-13,epsrel=1e-10)
        w=float((sum(v(half)*b.v[i,0]for i,v in F(g,p).items())*2**(2*h+5)).real)
        rows.append(dict(H=H,P=P,direct=q,ode=w,abs_error=abs(w-q),quadrature_error=e))
    assert max(t['abs_error']for t in rows)<1e-11
    return rows

def test281():
    rows=[]
    for u,v,x,a,b,P in [(.2,.9,.17,1.8,3.8,8.6),(.8,.53,.5,2.9,4.9,6.7),(.12,.15,.83,3.5,2.5,4.5)]:
        L=1-x;S=1+u+v;C=S*L+u*v;A=u+L;B=v+L
        def ww(w):
            z=-x*(L+(1-w)/w*C/S)/(A*B)
            return w**(a-1)*(1-w)**(b-1)*C**(2-P)/(P-1)/(A*B)*hyp2f1(1,1,P,z)
        direct=quad(ww,0,1,epsabs=1e-14,epsrel=1e-13)[0]/beta(a,b)
        def rr(t):
            r=x*t/S
            G=a/(a+b)*hyp2f1(1,b,a+b+1,1-r)
            return (1-t)**(P-2)*(C-x*L*t)**(1-P)*G
        transformed=quad(rr,0,1,epsabs=1e-14,epsrel=1e-13)[0]
        rows.append(dict(u=u,v=v,x=x,a=a,b=b,P=P,direct=direct,transformed=transformed,relative=abs(transformed/direct-1)))
    W,D=source281(data((281,)))
    n,T,E,H=powered281(W)
    assert max(r['relative']for r in rows)<1e-11
    return dict(scope='Only the inner scalar period and exact reduction inventory. No fixed-angle coefficient.',
                checks=rows,active=len(W),single_edge=len(D),power=n,bulk=len(T),edge=len(E),boundary=len(H),
                powers_S=[min(k[-1]-k[1]for k in T),max(k[-1]-k[1]for k in T)])

if __name__=='__main__':
    ans=dict(opposite=test448(),common=test281())
    (root/'results/v20rb9_check.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    print(ans)
