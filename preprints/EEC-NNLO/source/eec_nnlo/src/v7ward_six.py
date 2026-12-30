"""Remaining six PP pairs. Eliminate both directions and t by a quadratic angular recurrence."""
from functools import lru_cache
from math import comb
from scipy.special import beta,poch,hyp2f1
from scipy.signal import lfilter
from v7ward import ROOT,json,np,rows,old

def coeff(h,r,N):
    # (1-s)^(-h)(1-rs)^(-h)
    t=np.arange(1,N)
    l=np.r_[1.,np.cumprod((h-1+t)/t)]
    return np.convolve(l,l*r**np.arange(N))[:N]

def both(h,a,b,Z,N):
    P=a*b*Z
    x=1-a;y=1-b
    d0=(x-y)**2+4*P
    d1=2*P*(a+b)-2*d0
    d2=d0-2*P*(a+b)+P**2
    r0=y-x;r1=P-r0
    # N*s*D in the total lambda derivative certificate.
    v0=(r0*d1-2*r1*d0)/(4*P)
    v1=(2*r0*d2-r1*d1)/(4*P)
    Ex=coeff(h,x,N);Ey=coeff(h,y,N)
    rhs=np.convolve(Ex,[d0,d1/2])[:N]+np.convolve(Ex-Ey,[v0,v1])[:N]
    K=np.zeros(N+2)
    for i in range(N):
        K[i]=(rhs[i]-d1*(i+h-.5)*K[i-1]-d2*(i+2*h-2)*K[i-2])/(d0*(i+1))
    k=np.arange(1,N)
    return K[:N]*np.r_[1.,np.cumprod((1+k)/(2*h+k-1))]

def spokes(h,a,b,Z,N):
    # Cauchy coefficients before the t integral. Reserve slots for divided differences.
    n=N+10;k=np.arange(1,n)
    @lru_cache(None)
    def one(axis,inverse,p):
        r=1-(b if axis==2 else a)
        if p:
            f=one(axis,inverse,p-1)
            return (np.r_[f[1:],0.]-r*f)/(1-r)
        if inverse:
            s=coeff(h-1,r,n)
            return (2*h-1)/(h-1)*lfilter([1],[1,-(r+(1-r)*Z)],s)*np.r_[1.,np.cumprod(k/(2*h-2+k))]
        return coeff(h,r,n)*np.r_[1.,np.cumprod(k/(2*h-1+k))]
    @lru_cache(None)
    def single(axis,p,q):
        if p<0:return one(axis,True,q)
        val=np.zeros(n)
        for l in range(p//2+1):
            d=p-2*l
            C=comb(p,2*l)*(4*Z*(1-Z))**l*poch(.5,l)/poch(h,l)
            for i in range(l+1):
                for j in range(d+1):
                    cf=C*comb(l,i)*(-1)**i*comb(d,j)*Z**(d-j)*(1-2*Z)**j
                    val+=cf*one(axis,False,q+l+i+j)
        return val
    @lru_cache(None)
    def heavy(p,q):
        if p:
            H=heavy(p-1,q)
            J=single(2,p-1,q)
            return (np.r_[H[1:]-J[1:],0.]-(1-a)*H)/a
        if q:
            H=heavy(0,q-1)
            J=single(1,q-1,0)
            return (np.r_[H[1:]-J[1:],0.]-(1-b)*H)/b
        return both(h,a,b,Z,n)
    @lru_cache(None)
    def power(j,p,q,plus1,plus2,add1,add2):
        if plus1 and plus2:
            t=np.zeros(N)
            if p:t[0]=single(2,-1 if q==0 else q-1,p-1)[0]
            elif q:t[0]=single(2,-1,q-1)[0]
            else:t[0]=beta(h-1,h-1)/beta(h,h)*hyp2f1(1,1,h,1-Z)
        elif plus1:t=single(2,p-1,q)[:N]
        elif plus2:t=single(1,q-1,p)[:N]
        else:t=heavy(p,q)[:N]
        if add1:t=lfilter([1],[1,a-1],t)
        if add2:t=lfilter([1],[1,b-1],t)
        C=beta(2*h+j-int(plus1)-int(plus2)+np.arange(N),h-2)/beta(2*h,h)
        return t@C/(a**int(plus1)*b**int(plus2))
    return power

def evaluate(x,y,z,h,N=160):
    R=z*x*y;m=1-x-y+R;A=x-R;B=y-R;U=1-y;V=1-x
    ang=spokes(h,A/U,B/V,m*R/(A*B),N)
    out={}
    for i,j in old.residual()[:6]:
        data,den=rows(i,j)
        S1=[i==17 for i in den if i in (13,17)]
        S2=[i==18 for i in den if i in (14,18)]
        n=len(S1);v=len(S2)
        val=0.
        for (a,b,c,M,t,p,q,g),num,div in data:
            assert g==-2
            C=np.polyval(num[::-1],1-h)/np.polyval(div[::-1],1-h)
            val+=C*A**a*B**b*R**c*m**M*sum(ang(t,p,q,P,Q,n==2,v==2)for P in S1 for Q in S2)
        out[f'{i}_{j}']=val/(U**(n+den.count(29))*V**(v+den.count(30)))
    return out

def test():
    data=json.loads((ROOT/'results/v7ward.json').read_text())
    original=data['old_trace'][-1]
    res=[]
    for N in (48,120,300):
        pred=evaluate(*data['params'],N)
        err={k:abs(x-original[k])/(1+abs(original[k]))for k,x in pred.items()}
        res.append(dict(N=N,pred=pred,err=err))
        print(N,pred,max(err.values()))
    return res

def energy(z,h,order,nt=None):
    from v7ward_shared_check import gauss
    a0,wa=gauss(order,2*h,2*h-3)
    w0,ww=gauss(order,4*h-3,2*h)
    a,w=np.meshgrid(a0,w0,indexing='ij')
    x=(1-w)/(1-z*w);y=w*a
    R=z*x*y;m=1-x-y+R
    weight=wa[:,None]*ww[None,:]*w*(1-z)/(1-z*w)**2
    weight*=((x*y)**(2*h)*m**(2*h-1))/(a**(2*h-1)*(1-a)**(2*h-4)*w**(4*h-4)*(1-w)**(2*h-1))
    if nt is not None:
        vals={}
        for xx,yy,b in zip(x.ravel(),y.ravel(),weight.ravel()):
            for key,v in evaluate(xx,yy,z,h,nt).items():vals[key]=vals.get(key,0)+b*v
        return vals
    # Direct unreduced angular denominators, independent of t recurrence.
    s=order
    A=x-R;B=y-R
    Z=(m*R/(A*B)).reshape(-1,1)
    u0,wu=gauss(s,h-1,h);q0,wq=gauss(s,h-.5,h-.5)
    t0,wt=gauss(s,2*h-2,h-2)
    u=np.repeat(u0,s)
    v=Z+u*(1-2*Z)+2*np.sqrt(u*(1-u)*Z*(1-Z))*(np.tile(q0,s)*2-1)
    pol=(wu[:,None]*wq[None,:]).ravel()/(beta(2*h,h)*beta(h,h)*wq.sum())
    first=A.reshape(-1,1);second=B.reshape(-1,1);mass=m.reshape(-1,1)
    ans={}
    for i,j in old.residual()[:6]:
        terms,d=rows(i,j)
        norms=np.zeros((5,*v.shape))
        for t,tw in zip(t0,wt):
            den={17:first*t*u,18:second*t*v,
                 13:mass*(1-t)+first*(1-t*u),
                 14:mass*(1-t)+second*(1-t*v)}
            tweight=tw*t*t*pol*u/np.prod([value for k,value in den.items()if k in d],axis=0)
            for l in range(5):
                norms[l]+=tweight
                tweight=tweight*t
        @lru_cache(None)
        def moment(t,p,q):
            return ((norms[t]*v**q)@(u**p)).reshape(s,s)
        value=0.
        for (aa,b,c,M,t,p,q,g),num,div in terms:
            C=np.polyval(num[::-1],1-h)/np.polyval(div[::-1],1-h)
            value+=C*A**aa*B**b*R**c*m**M*moment(t,p,q)
        ans[f'{i}_{j}']=np.sum(weight*value/((1-y)**d.count(29)*(1-x)**d.count(30)))
    return ans

def run():
    fixed=test()
    vals=[]
    for n in (14,20):
        t=energy(.5,6.23,n)
        u=energy(.5,6.23,n,200)
        dif={k:abs(t[k]/u[k]-1) for k in t}
        print(n,t,u,dif,flush=True)
        vals.append(dict(order=n,terms=200,direct=t,reduced=u,relative=dif))
    data=dict(fixed=fixed,energy=vals,h=6.23,z=.5,indices=[list(x)for x in old.residual()[:6]])
    (ROOT/'results/v7ward_six.json').write_text(json.dumps(data,indent=2)+'\n')

if __name__=='__main__':run()
