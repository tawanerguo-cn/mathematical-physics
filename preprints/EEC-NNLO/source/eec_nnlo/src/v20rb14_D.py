"""Four-state identity for D=1+Lt+xr f, checked in a convergence domain."""
from v20rb14_check import grid,np,beta
from v20master_rr import root
import json

def direct(h,x,n):
    d=3*h;A=h-1;B=h
    S=A+B;P=2*h+1
    L=1-x
    v,w=grid(n,B,A)
    y,Y=grid(n,d,1)
    u,Z=grid(n,1,P-3)
    t=(u/(1-u))[None,:,None]
    r=(v/(1-v))[None,None,:]
    y=y[:,None,None]
    g=1+t+x*y*t*r
    f=1+L*y*t
    e=1+(1-x*y)*t
    a=1+L*t
    D=a+x*f*r
    fs=(f*g)**(-P)
    W=w[None,None,:]*Y[:,None,None]*Z[None,:,None]*(1+t)**(P-2)/beta(h,h)
    phi=fs-e**(-P)
    def rows(s):return np.array([(W*col).sum()for col in s])
    T=rows([phi*a*f/D,phi*a/D,phi*f**2/D,phi*f/D])
    R=rows([phi*f/(1+r),phi/(1+r)])
    V=rows([y*t*f*fs/g,y*t*fs/g])
    U=rows([y*t*f*fs/g,y*t*a*fs/g])
    m=P-2
    al=d+P-1
    I=np.eye(2)
    H=al*I+np.array([[0,0],[m,-m-d]])
    H1=(al+1)*I+np.array([[-m,m],[0,-d]])
    low=-S*R-P*x*V
    row0=(A*I+x*H)@T[:2]+x*((P+B)*I-H1)@T[2:]+low+P*x*U
    row1=(A*I+H)@T[:2]+(x*(P+B)*I-H1)@T[2:]+low+P*U
    return T,np.r_[row0,row1]-x*(P-1)*T

def check():
    h=5.375
    out=[]
    for x in (.21,.5,.71):
        for n in (26,46,72):
            v,rhs=direct(h,x,n)
            gradient=direct(h,x+1e-20j,n)[0].imag*1e20*x*(1-x)
            err=np.abs((rhs-gradient)/v)
            print('D',x,n,max(err),flush=True)
            out.append(dict(x=x,n=n,kernel=v.tolist(),gradient=gradient.tolist(),rhs=rhs.tolist(),scaled=err.tolist()))
    (root/'results/v20rb14_D.json').write_text(json.dumps(dict(h=h,
        scope='Angular differential identities for the common pole of 243 and 335. No Laurent extraction.',
        checks=out),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':check()

