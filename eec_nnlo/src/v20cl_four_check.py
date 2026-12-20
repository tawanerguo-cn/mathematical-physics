"""Direct 1+4 phase-space check at fixed z. No Schwinger parameters."""
from v20cl_check import np,beta,gamma,jac
from v20cl_four import read4,compile4,value4,ctx,C,colors,results
from collections import defaultdict
from math import comb
import json,time

def direct(h,z,n,T):
    U=2*h+1
    x,J=jac(n,U-2,U+2*h-4)
    J*=x**2*(1-x)**4
    v,L=jac(n,U-2,2*h-2)
    L*=v**2*(1-v)**2
    w,M=jac(n,2*h,h-2)
    M*=(1-w)**2
    t,I=jac(n,h,h,True)
    c,K=jac(n,h-.5,h-.5,True)
    r,H=jac(6,h-2,h-2)
    H*=r**2*(1-r)**2/beta(h,h)
    # x,v detector energies, w fraction of spectator mass M assigned to leg 4;
    # t,c position of leg 4 in the M rest frame. r is the polar angle in 23.
    v,L,w,M,t,I,c,K=[a.reshape([n if i==k//2 else 1 for i in range(4)]) for k,a in enumerate([v,L,w,M,t,I,2*c-1,K])]
    tabs={}
    for e,R in T.items():
        A=defaultdict(lambda:defaultdict(float))
        for ci,k,m,p,d in R:A[tuple(map(int,m))][colors[ci]]+=p/d*(h-1)**k
        tabs[e]=A
    values=defaultdict(float)
    for a,j in zip(x,J):
        y=(1-a)*v/(1-z*a);mass=(1-a)*(1-v)
        g=z*a*y;A=a-g;B=y-g
        Z=z*mass/((1-z*a)*(1-z*y))
        q=A*t*w
        d=B*(t+Z-2*t*Z-2*np.sqrt(t*(1-t)*Z*(1-Z))*c)*w
        weight=j*L/(1-z*a)**U*M*I*K
        a0=A-q;a1=B-d;a4=mass*w
        R=mass*(1-w)
        Y=R*g/(a0*a1);D=R*q/(a0*a4);F=R*d/(a1*a4)
        weight/=((g+a0+a1+R)**2)
        base={e:weight/g**e.count(3)/R**e.count(12)/(a0+R)**e.count(13)for e in T}
        for u,hk in zip(r,H):
            p=u+(1-2*u)*Y
            l=u+(1-2*u)*D
            sig=u*(1-u)*4*Y*(1-Y)
            sig2=u*(1-u)*2*(Y+D-F-2*Y*D)
            b=[np.ones((1,1,1,1)),p,p**2+sig/(2*h),p**3+3*p*sig/(2*h)]
            bc=[l,l*p+sig2/(2*h),l*b[2]+2*p*sig2/(2*h),l*b[3]+3*p**2*sig2/(2*h)+3*sig*sig2/(2*h*(2*h+2))]
            cache={}
            def avg(i,j,k):
                key=i,j,k
                if key not in cache:
                    arr=[b,bc,[m-n for m,n in zip(b,bc)]][k]
                    cache[key]=sum(comb(j,t)*(-1)**t*arr[i+t]for t in range(j+1))
                return cache[key]
            for e,N in tabs.items():
                wt=base[e]*hk/(u*a0)**e.count(5)/((1-u)*a0)**e.count(9)
                for m,row in N.items():
                    z0,z2,z3,z4,t2,t3,t4,Rp,Xp,Yp=m
                    v1=avg(t2,t3,Xp+2*Yp)
                    for s,jj in zip([g,a0*u,a0*(1-u),q,a1,d,R,a4],[z0,z2,z3,z4,t2+t3,t4,Rp,Xp+Yp]):
                        if jj:v1=v1*s**jj
                    val=np.sum(wt*v1)
                    for col,fac in row.items():values[e,col]+=fac*val
    norm=(np.exp(-3*np.euler_gamma*(h-1))/h*(gamma(h)/gamma(2*h))**3*(z*(1-z))**(h-1)/beta(h,h)/2)
    return {k:float(v*norm)for k,v in values.items()}

def run(h=6.37,z=.5,ns=(8,12,16)):
    ctx.prec=485
    T=read4();t=time.time()
    f=value4(C(str(h))-1,compile4(T),[str(z)],255)
    ans=[dict(shape=e,color=c,fuchs=float(val.real))for e,R in f.items()for c,val in R[str(z)].items()]
    print(len(ans),'Fuchs',time.time()-t,flush=True)
    for n in ns:
        D=direct(h,z,n,T)
        assert len(ans)==len(D)
        for r in ans:
            q=D[tuple(r['shape']),r['color']]
            r['jacobi_'+str(n)]=q
            r['rel_'+str(n)]=abs(q/r['fuchs']-1)
        print(n,max(i['rel_'+str(n)]for i in ans),time.time()-t,flush=True)
    (results/'v20cl_four_check.json').write_text(json.dumps(dict(h=h,z=z,rows=ans),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

