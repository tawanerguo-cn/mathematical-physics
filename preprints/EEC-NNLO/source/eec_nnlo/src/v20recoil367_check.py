"""Check selected positive angular kernels by three-dimensional quadrature."""
from v20recoil367_eval import *
from v20rb14_check import grid,np
def direct(m,b,x,n):
    g=int(m>=2)
    p=1+2*(m%2)
    R,A=grid(n,1+b,b*(1+2*g))
    T,W=grid(n,1,2*b*(1+g))
    Y,Z=grid(n,p*b,1)
    R=R[None,None,:];T=T[None,:,None]
    weight=W[None,:,None]*A[None,None,:]
    c=(1-x*T)*(1-R)
    s=0
    for y,w in zip(Y,Z):
        f=1-T+(1-x)*y*T
        u=(1-x*T,1-x*y*T,c+x*R*T*f,f*(1-R+x*y*T*R))[m]
        s+=float((weight*u**(-2*b)).sum())*w
    return s*b**3
def component(m):
    R,Y,T=sys0(m)
    j=R.offset[R.poles.index(1+H.r)]
    u=T.poles.index(1+H.t)
    assert Y.B[0]==H.eye(R.d)and T.B[u]==H.eye(T.n)
    return T.offset[u]+j
def check():
    ctx.prec=650
    b=3.385
    rows=[]
    for m in range(4):
        A=basis(m,C(str(b)),210)
        key=component(m)
        coord=['0.29','0.5','0.74']
        vals=A.values(coord,180,vector=True)
        for p in coord:
            q=float(vals[p][key,0].real)
            err=[]
            for n in (36,66,112):
                v=direct(m,b,float(p),n)
                e=abs(v/q-1)
                err.append(e)
                rows.append(dict(mode=m,x=p,N=n,component=key,system=q,integral=v,relative=e))
            print(m,p,q,err,flush=True)
    (root/'results/v20recoil367_check.json').write_text(json.dumps(dict(scope='Interior angular kernel x, before the three outer integrations.',b=b,checks=rows),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':check()
