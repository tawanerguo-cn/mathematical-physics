"""Wide-angle double-soft face of RR minus the v13 single lift, in four dimensions."""
import json
import numpy as np
from v13tree import R,cols,root,five,four,pairs
from v13local import inv,obs,mapped,bump
from v13spin import term
from v13double import hard,samples,iv
ds=((0,1),(0,2),(1,2))
def shape(vectors,hardv=None):
    v=np.array(vectors,R)
    p=np.column_stack([np.ones(2,R),v/np.sqrt((v*v).sum(1))[:,None]])/2
    a=inv(np.vstack([p,hard() if hardv is None else hardv]))
    return a[2:,2:],a[0,2:],a[1,2:],a[0,1]
def event(data,r,t):
    H,A,B,W=data
    s=np.zeros((5,5),R)
    s[0,1]=r*t*t*W
    s[0,2:]=t*r*A
    s[1,2:]=t*B
    s=s+s.T
    s[2:,2:]=H
    return s/(s.sum()/2)
def pieces(data,r,t,F,N,f):
    H,A,B,W=data
    u=r*A;v=B;w=r*W;U=u+v
    # RR, hard-soft, soft-soft AP, soft-soft bump, soft-soft spin
    out=np.zeros(5,R)
    for g in range(3):
        def c(i,j):return N if g in (i,j) else 2*F-N
        a,b=[i for i in range(3) if i!=g]
        T=(2*H[a,b]+H[a,g]**2+H[b,g]**2)/(H[a,g]*H[b,g])
        for i,j in ds:
            L=H[i,j]
            def E(z):return L/z[i]/z[j]
            def total(z):return sum(c(m,n)*H[m,n]/z[m]/z[n] for m,n in ds)
            P=T*c(i,j)/3
            x,y=u[i]/U[i],u[j]/U[j]
            ls=L/w*(1/u[i]/v[j]+1/u[j]/v[i])-E(u)*E(v)
            ld=(1-(x+y-2*x*y)/2)*ls+(x-y)**2/w**2-2*E(U)/w
            kd=E(U)/w-(x-y)**2/w**2
            out[0]+=P*(E(u)*total(v)/2+N*ld/2+f*kd)
            for e,z in [(u,v),(v,u)]:
                for m,n in ds:
                    for l,k in [(m,n),(n,m)]:
                        if e[l]<H[l,k]*min(z):
                            out[1]+=P/2*E(z)*(c(l,k)-N*((m,n)==(i,j)))*H[l,k]/e[l]/(e[l]+e[k])
            for k in range(3):
                d=w/U[k]
                V=U-d*H[k]
                alpha=min(V)
                if d>=alpha:continue
                x=u[k]/U[k];X=x*(1-x)
                if k in (i,j):
                    p,a0=1/X-2+X,1-2*X
                    q,z,a1=bump(t*alpha,t*U[k])-np.array([-1.5,-11/6,2/3])*t*alpha
                    out[2]+=P/2*E(V)/w*(N*p+f*a0)
                    out[3]+=P/2*E(V)/w*(N*z+f*a1)*2*d/alpha*(1-d/alpha)
                D=(u-x*V-(1-x)*d*H[k])/np.sqrt(w)
                out[4]+=P/3*(f-N/2)/w*(2*X*E(V)-(D[i]/V[i]-D[j]/V[j])**2)
    return out*r*r
def predict(data,r,t):
    return iv@np.array([pieces(data,r,t,*v) for v in samples])
def exact(s,t,r):
    ff,mat=four()
    ans=np.zeros((5,6,3),R)
    ans[:,0]=np.outer(five()(s).sum(1),obs(s))
    flags=[]
    for i in range(5):
        for j in range(i+1,5):
            for k in range(5):
                if k in (i,j):continue
                if 5*s[i,j]>=s[i,k]+s[j,k]:continue # y >= 1/6
                m,x,y,H=mapped(s,i,j,k)
                alpha=min(m[l,n] for l,n in pairs)
                if y>=alpha:continue
                flags.append('%d%d|%d'%(i,j,k))
                q,g=np.einsum('rcuv,uv->rc',mat,ff(m))
                def ap(z):
                    v=z[0]*q+z[1]*g
                    v[3:]+=z[2]*g[1:3]
                    return np.outer(2*v/s[i,j],obs(m))
                d=1/(1-x+x*y)+1/(x+(1-x)*y)
                X=x*(1-x)
                a=ap((d-R("1.5"),d-2+X,1-2*X))
                b=ap(bump(alpha,H))*2*y/alpha*(1-y/alpha)/(1-y)
                c=np.outer(term(s,i,j,k,m,x,y,H),obs(m))/(3*s[i,j])
                if j==1:
                    ans[:,2]+=a;ans[:,3]+=b;ans[:,4]+=c
                else:
                    ans[:,1 if k>=2 else 5]+=a+b+c
    return ans*t**4*r**2,flags
directions=[[(1,1,-3),(-1,2,3)],[(5,2,-2),(3,5,-4)],[(0,1,0),(-2,1,1)],[(5,3,-4),(2,5,0)]]
def ordered(data,F,N,f):
    H,A,B,W=data
    Y=np.zeros(4,R)
    for g in range(3):
        a,b=[i for i in range(3) if i!=g]
        T=(2*H[a,b]+H[a,g]**2+H[b,g]**2)/(H[a,g]*H[b,g])
        for i,j in ds:
            c=N if g in (i,j) else 2*F-N
            P=T*c/3
            ea=H[i,j]/A[i]/A[j]
            eb=H[i,j]/B[i]/B[j]
            ls=H[i,j]/W*(1/A[i]/B[j]+1/A[j]/B[i])-ea*eb
            Y[0]+=P*N/2*((A[i]/B[i]+A[j]/B[j])*ls/2-2*eb/W)
            for k in (i,j):Y[1+k]+=P*N/2*eb*B[k]/A[k]**2
    return Y
def flags_for(data,r,eta=None):
    H,A,B,W=data
    U=r*A+B
    fl=[]
    for k in range(3):
        d=r*W/U[k]
        if d<min(U-d*H[k]):fl.append('01|%d'%(k+2))
        for l in range(3):
            if k==l:continue
            if r*A[l]<H[l,k]*min(B):fl.append('0%d|%d'%(l+2,k+2))
            if B[l]<r*H[l,k]*min(A):fl.append('1%d|%d'%(l+2,k+2))
        if eta is not None and eta<B[k]*min(B)/A[k]:fl.append('0%d|1'%(k+2))
    return sorted(fl)
def arr(a):
    return np.array(a,float).tolist()
def run():
    fixed=[]
    for idx,ratio in [(0,'.8'),(1,'.4'),(2,'.8'),(3,'.8'),(0,'.2')]:
        d=shape(directions[idx]);r=R(ratio)
        for tv in ('1e-5','1e-7','1e-9'):
            t=R(tv)
            p=predict(d,r,t)[:,:,None]*obs(d[0])
            e,fl=exact(event(d,r,t),t,r)
            assert sorted(fl)==flags_for(d,r)
            assert not np.any(e[:,5])
            e=e[:,:5]
            rem=lambda a:a[:,0]-a[:,1:].sum(1)
            scale=1+np.max(abs(p[:,0]),axis=0)
            err=np.max(abs(e-p)/(scale+abs(p)),axis=(0,2))
            delta=np.max(abs(rem(e)-rem(p))/(scale+abs(rem(p))))
            fixed.append(dict(index=idx,r=float(r),t=float(t),support=fl,scaled=arr(err),residual_error=float(delta),predicted=arr(p[:,:,0]),direct=arr(e[:,:,0])))
            print(idx,ratio,tv,fl,err,delta,flush=True)
    d=shape(directions[0]);H,A,B,W=d
    cuts=B*min(B)/A
    y=iv@np.array([ordered(d,*v) for v in samples])
    check=[]
    for v in ('.03','.05','.15','.5'):
        eta=R(v)
        pred=eta*y[:,0]+y[:,1:]@(eta>cuts).astype(R)
        p=np.outer(pred,obs(H))
        for tv in ('1e-4','1e-6','1e-8'):
            t=R(tv);r=eta*t
            e,fl=exact(event(d,r,t),t,r)
            assert sorted(fl)==flags_for(d,r,eta)
            a=(e[:,0]-e[:,1:].sum(1))/t
            err=np.max(abs(a-p)/(1+abs(p)))
            print(v,tv,p[:,0],a[:,0],err,flush=True)
            check.append(dict(t=float(t),eta=float(eta),support=fl,direct=arr(a),predicted=arr(p),scaled=float(err)))
    return dict(scope='NS, sum(S5)/12, Q=1, b=0, fixed directions. No integrated cross section.',colors=cols,tests=['constant local','6z(1-z)','2z^3(1-z)'],directions=directions,
                fixed_columns=['RR','hard-soft','soft-soft AP','soft-soft ZL','soft-soft spin'],
                fixed_note='t^4 r^2 times each term. Printed values use test 0. Errors maximize over all three tests. Scale 1+|prediction|+max_color|RR leading| per test.',
                fixed=fixed,ordered_note='r=eta*t. t^3 r^2 (RR - S1), all tests. Scale 1+|prediction|.',cuts=arr(cuts),ordered_coefficients_Y_M=arr(y),ordered=check)
if __name__=='__main__':
    (root/'results/v14soft.json').write_text(json.dumps(run(),indent=1,allow_nan=False)+'\n')
