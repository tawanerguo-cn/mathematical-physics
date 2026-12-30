from v15joint import *
def cone(p,i,d):
    e=p[i,1:]/p[i,0]
    k=np.array([.23,.42,-.17],R)
    k=k-e*(e@k)
    z=d/(2*p[i,0])
    return np.r_[R(1),(1-2*z)*e+2*np.sqrt(z*(1-z))*k/np.linalg.norm(k)]/2

from v14triple import branches
from scipy.special import spence
def correction(s):
    ff,mat=four()
    out=np.zeros((5,3),R)
    for i,j in combinations(range(5),2):
        for k in range(5):
            if k in (i,j) or 5*s[i,j]>=s[i,k]+s[j,k]:continue
            m,x,y,H=mapped(s,i,j,k)
            a=min(m[l,n] for l,n in pairs)
            if y>=a:continue
            Q,G=np.einsum('rcuv,uv->rc',mat,ff(m))
            def change(u):
                if u>y:return (y/u)/(u+y)
                if u==y:return R(0)
                return -1/(u+y)
            val=change(s[i,k]/H)+change(s[j,k]/H)
            delta=R(np.arccos(R(-1)))**2/6-2*spence(1-float(a))
            val-=delta*2*y/a*(1-y/a)/(1-y)
            out+=2*val/s[i,j]*np.outer(Q+G,obs(m))
    return out
def smooth(r,t):
    return (r*(t>1)+t*(r>1))/(r+t)
def sharp(r,t):return int(min(r,t)>1)
def compare(raw,lead,r,t):
    tree,old,corr=raw
    new=old-corr
    scale=1+np.max(abs(lead),axis=0)+np.max(abs(tree),axis=0)
    A=old-lead*smooth(r,t);B=new-lead*sharp(r,t)
    D=corr-lead*(smooth(r,t)-sharp(r,t))
    return dict(r=float(r),t=float(t),err=[float(np.max(abs(v)/scale))for v in [A,B,D]],
        lead=lead[:,0].astype(float).tolist(),old=old[:,0].astype(float).tolist(),new=new[:,0].astype(float).tolist())
def measure(s):
    a,_=direct(s)
    return np.array([a[:,0],a[:,5],correction(s)])
def event(i,r,t,w,d):
    p,_,H,_=geom()
    n=cone(p,i,d) if i>=0 else geom()[1]
    A=inv(np.vstack([p,n]))[:3,3]
    x=r*w*min(A);u=t*w*w*min(A)*A[0]
    s=inv(np.vstack([split(p,x,u/H[0,1],R('.43')),w*n]))/(1+w)
    z=measure(s)*x*w*w*u*min(A)
    h=predict(H,A,2.,2.)[:,5,None]*obs(H)*min(A)
    return dict(compare(z,h,r,t),i=i,d=float(d),w=float(w))
def triplelead(H,x,F,N,f):
    w=0
    for g in range(3):
        Q=N if g==0 else F
        a,b=[i for i in range(3) if i!=g]
        T=(2*H[a,b]+H[a,g]**2+H[b,g]**2)/(H[a,g]*H[b,g])
        w+=T/3*sum(Y*(P+C-Q)for P,C,Y in branches(Q,x,F,N,f))
    return w
def triple(x,r,t,S):
    p,_,H,_=geom()
    z=[]
    for i in range(4):
        q=split(p,x,S/H[0,1],R('.43')+i*np.arccos(R(-1))/2)
        P,K,*rest=q;z0=r*S/(1-t*S);y=t*S
        axis=np.cross(P[1:],K[1:]);axis=np.r_[R(0),axis/np.linalg.norm(axis)]
        dt=axis*np.sqrt(z0*(1-z0)*S*y)
        v=np.array([z0*P+(1-z0)*y*K+dt,(1-z0)*P+z0*y*K-dt,(1-y)*K,*rest])
        s=inv(v)
        assert max(abs(v.sum(0)-p.sum(0)))<1e-14 and abs(s[0,1]/(t*S*S)-1)<1e-10
        z.append(measure(s)*s[0,1]*s[0,2])
    h=iv@np.array([triplelead(H,x,*q)for q in samples])
    return dict(compare(np.mean(z,axis=0),h[:,None]*obs(H),r,t),x=float(x),S=float(S))
def run():
    arr=[];tri=[]
    for w0 in ['1e-3','1e-5','1e-7']:
        w=R(w0)
        for r,t in [(R('.39'),R('1.68')),(R('2.1'),R('1.25'))]:
            for i in [0,1,-1]:
                a=event(i,r,t,w,np.sqrt(w))
                print('joint',w,i,r,a['err'],flush=True)
                arr.append(a)
            a=triple(R('.42'),r,t,w)
            print('tri',a,flush=True)
            tri.append(a)
    (root/'results/v16joint.json').write_text(json.dumps(dict(scope='4d only. Three smooth weights. Errors old, sharp, difference. Triple S=s_aps, joint A_i=d except i=-1.',colors=cols,triple=tri,joint=arr),indent=1)+'\n')
if __name__=='__main__':run()
