"""Deterministic all-angle PP with ordered Laurent coefficients delta then nu."""
import json,gzip,time
import numpy as np
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
from math import prod
from flint import fmpq_mpoly_ctx,fmpq
from v20ab_fastmom import nodes,matrix,contract,det
from v20ab_pptensor import poly3
ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def charts():return [v for v in json.loads((ROOT/'results/v20ab_pporders.json').read_text(encoding='utf-8'))if v['kind']=='PP']
@lru_cache(None)
def table(z,b):
    zz=Fraction(str(z));P,Q=zz.numerator,zz.denominator
    raw=json.loads(gzip.decompress((ROOT/'data/v20na_pp.json.gz').read_bytes()))
    T=fmpq_mpoly_ctx.get(('E','T','H'))
    U,V,H=T.gens()
    tau=1 if b else V
    sm=V if b else 1
    D=Q-P+P*U
    A=U*tau*(Q*(1+V)-P*(1-U)*tau)
    B=tau*(1-U)*(D*(1+V)-P*U*tau)
    W=P*tau**2*U*(1-U)
    m=sm*(D*(1+V)-P*U*(1-U)*tau)
    pw=[[k**j for j in range(23)]for k in (A,B,m,W)]
    data={}
    for key,(ns,d)in raw.items():
        degree=sum(ns[0][:4]);rdeg=max(x[4]for x in ns)
        rows={}
        for i,j,k,l,a,p,q in ns:
            assert i+j+k+l==degree
            rows.setdefault((i,j,k,l),[]).append((a,fmpq(p,q)))
        p0=T.constant(0)
        for I,entries in rows.items():
            p0+=prod(t[j]for t,j in zip(pw,I))*sum(c*H**a*(1+H)**(rdeg-a) for a,c in entries)
        ff=Q**degree if Q>500 else 1
        data[key]=(np.array([[*v,float(c/ff)]for v,c in p0.terms()],float),degree,rdeg,ff)
    return data

def L(n,x,y):
    a=np.abs(x)<.35
    with np.errstate(divide='ignore',invalid='ignore'):
        val=(-np.log(y)-sum(x**i/i for i in range(1,n)))/x**n
    if np.any(a):
        c=x[a];w=0
        for k in range(36,-1,-1):w=w*c+1/(n+k)
        val[a]=w
    return val
from v20ab_pptensor import phi as original_phi
def density(z,e,eta):
    M=np.array(e['M'],int);b=e['bits']
    par=[v.reshape(tuple(len(v)if i==j else 1 for j in range(3)))for i,v in enumerate(eta)]
    I,T,H=[prod(p**q[i]for p,q in zip(par,M))for i in range(3)]
    alpha=np.sqrt(1-z)/(1+np.sqrt(1-z));U=alpha*I
    t,s=(1/(1+T),T/(1+T))if b[1]else(T/(1+T),1/(1+T))
    h,r=(1/(1+H),H/(1+H))if b[2]else(H/(1+H),1/(1+H))
    du=1-z+z*U;X=U/du;Y=1-U;g=z*X*Y
    d=1-g;W=t*t*g;A=t*X*(1-z*t*Y);B=t*Y*(1-z*t*X)

    x=X*t;y=Y*t
    m=s*(1-g*t);u=h*m;Z=z*m/(1-z+z*m)
    am=A+m;bm=B+m;au=A+u;bu=B+u
    c=(h*am*bu+h*bm*au+r*r*m*W)/2
    Q=Fraction(str(z)).denominator
    parts={}
    for k,(p,n,j,ff)in table(z,b[1]).items():
        parts[k]=poly3(p,eta,M,alpha,not b[2],j)/(du*(1+T)**2)**n/(1+H)**j*(ff/Q**n)
    p=parts
    rat=-p['C']/(h*r**2*m**2*B**2*bm**2*A**2*am**2*bu**4*au**4)
    sx=-p['SX']/(h*bm*bu*am*m**2*au**5)
    sy=-p['SY']/(h*bm*au*am*m**2*bu**5)
    xy=-p['XY']/(h*bm*bu*am*au*r**2*m**2)
    xm=-p['XM']/(h*m*bm*am*au*r**2*A**2*bu**3)
    ly=-p['LY']/(h*m*bm*bu*am*r**2*B**2*au**3)
    lm=-p['LM']/(h*m*bm*bu*am*au*c)
    ph,_,pd,_=original_phi((h*am*au)*(h*bm*bu)/c**2)
    vx=r*A/au;vy=r*B/bu;qx=h*am/au;qy=h*bm/bu
    obj=rat+sx*L(4,vx,qx)+sy*L(4,vy,qy)+xy*np.log(Z)+lm*ph
    obj+=xm*L(2,vy*Z,1-vy*Z)+ly*L(2,vx*Z,1-vx*Z)

    J=det(tuple(map(tuple,M)))*I*T*H/prod(par)
    fac=J*alpha*t*d*(x*y)**2*m*r/(du*(1+T)**2*(1+H)**2)
    mrate=M[:,1]if b[1]else np.zeros(3,int)
    chi=e['chi']
    logs=np.stack([(fac*(xy*mrate[i]+lm*pd*chi['36'][i]
                           -(sx/vx**4 if chi['3'][i]else 0)*chi['3'][i]
                           -(sy/vy**4 if chi['6'][i]else 0)*chi['6'][i])).ravel()for i in range(3)])
    return np.broadcast_to(u,obj.shape).ravel(),np.broadcast_to(m*r,obj.shape).ravel(),(fac*obj).ravel(),logs,mrate
def evaluate(z,n,scale=1,power=1):
    start=time.time()
    idx=np.array([a.ravel()for a in np.meshgrid(*([np.arange(n)]*3),indexing='ij')])
    deg=np.broadcast_to(power,(3,));sc=np.broadcast_to(scale,(3,))[:,None]
    x=nodes(n)
    den=sc+(1-sc)*x
    eta=(x/den)**deg[:,None]
    jac=deg[:,None]*sc/den*eta/x
    pref=np.prod(np.take_along_axis(jac,idx,1),axis=0)
    ans=[];v=x[idx]
    for e in charts():
        u,t,F,A,mr=density(z,e,eta)
        def put(base,L):
            return contract(v,idx,pref,deg,e['mass'],u,base,L,n)
        if not e['bits'][2]:part=np.array([np.zeros(5),put(F,A)])
        else:
            assert e['M'][2]==[0,0,1]and deg[2]==1 and not np.any(A[2])
            W=matrix(n,1,1)[:,:,0]/matrix(n,0,1)[0,:,0]
            a,b=W[:,idx[2]]*v[2]

            pole=put(a*F,a*A)
            b=b+a*np.log(t/(u*v[2]))
            # The remaining delta derivative is ln(u) times the leading
            # endpoint residue, i.e. d/dnu of its Laurent jet.
            deriv=shift(v,idx,pref,deg,e['mass'],u,a*F,a*A,n)
            part=np.array([pole,put(b*F,b*A)+deriv])
        ans.append(part)
    return dict(z=z,n=n,scale=scale,power=power,total=np.sum(ans,axis=0).tolist(),seconds=time.time()-start,parts=np.array(ans).tolist())
def shift(x,idx,pref,deg,ga,u,F,A,n):
    from v20ab_fastmom import jetsmul
    from math import factorial
    g=np.array(ga)*deg;d=int(np.sum(g>0))+2
    z=np.log(u)-g@np.log(x)
    fac=pref*np.prod(x[g>0],axis=0)
    phi=np.array([z**i/factorial(i)for i in range(d+1)])
    obj=F-np.sum(A*deg[:,None]*np.log(x),axis=0)
    W=[matrix(n,int(q),d)[:,i,:]for q,i in zip(g,idx)]
    out=np.zeros_like(phi)
    for i in [-1,0,1,2]:
        if i>=0 and np.all(A[i]==0):continue
        B=phi
        for j,w in enumerate(W):B=jetsmul(B,w[:,:,int(j==i)])
        h=int(i<0 or g[i]==0)
        out[h:]+=B[:d+1-h]*(obj if i<0 else A[i]*deg[i])
    m=np.zeros(6);m[-d-1:]=np.sum(out*fac,axis=-1,dtype=np.longdouble)
    return np.arange(-3,2)*m[1:]

if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        n=int(arg)
        v=evaluate(.5,n,1.16)
        print(n,v['total'],v['seconds'],flush=True)
        path=ROOT/f'results/v20na_pp_{n}.json'
        path.write_text(json.dumps(v,indent=1)+'\n',encoding='utf-8')
