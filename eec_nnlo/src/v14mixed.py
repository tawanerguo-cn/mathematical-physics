"""One soft wide-angle gluon and one finite-fraction collinear pair.
Outer (soft) projection kept differential in direction. Parent azimuth averaged."""
from v14triple import branches,hard,R,iv,samples,kernel,bump,inv,quad,root,json,np,cols,pi
from v13local import split,ct
from v13spin import spin
from itertools import combinations,permutations
ds=list(combinations(range(3),2))
def geom():
    p=hard()
    n=np.array([1,1,-3],R)
    n=np.r_[R(1),n/np.linalg.norm(n)]/2
    M=inv(np.vstack([p,n]))
    return p,n,M[:3,:3],M[:3,3]
def pieces(H,A,x,u,w,F,N,f):
    out=np.zeros(5,R)
    m=min(A)
    # RR, eikonal lift, hard spectators, soft spectator, soft-spectator AP alone
    for g in range(3):
        Q=N if g==0 else F
        def color(i,j):return N if g in (i,j) else 2*F-N
        a,b=[i for i in range(3) if i!=g]
        T=(2*H[a,b]+H[a,g]**2+H[b,g]**2)/(H[a,g]*H[b,g])
        q,h,v=kernel(x,0)
        p=F*q if g else N*h+f*v
        def prob(q,h,v):return F*q if g else N*h+f*v
        def trig(B,I,J):
            return B*int(w*I<u*B)/(I*(I+J))
        for P,C,Y in branches(Q,x,F,N,f):
            legs=[(0,x,(Q+P-C)/(2*Q)),(0,1-x,(Q+C-P)/(2*Q)),(1,1,1),(2,1,1)]
            for (i,r,l),(j,s,k) in permutations(legs,2):
                if i!=j:
                    out[1]+=T/3*Y*color(i,j)*l*k*trig(r*s*H[i,j],r*A[i],s*A[j])
        for i,j in ds:
            E=T/3*color(i,j)*H[i,j]/(A[i]*A[j])
            out[0]+=E*p
            for a in [1,2,3]:
                W=(N*(i==0)) if a==3 else color(0,a)-N*((0,a)==(i,j))
                L=w*A[0] if a==3 else H[0,a]
                t=u/(L*w*m)
                if t>=1:continue
                B=bump(w*m,L)-np.array([-1.5,-11/6,2/3])*w*m
                out[2+(a==3)]+=E*W/(2*Q)*(p+2*t*(1-t)*prob(*B))
                if a==3:out[4]+=E*W/(2*Q)*p
    return out
def predict(x,u,w):
    H,A=geom()[2:]
    return iv@np.array([pieces(H,A,x,u,w,*v) for v in samples])
def direct(x,u,w):
    p,n,H,A=geom()
    vals=[]
    for a in range(4):
        s=inv(np.vstack([split(p,x,u/H[0,1],R('.24')+a*pi/2),w*n]))/(1+w)
        v=ct(s)[0][:,0]
        vals.append(np.array([quad(s),v,spin(s)[:,0]])*w*w*u)
    return np.mean(vals,axis=0)
def run():
    x=R('.39');p,n,H,A=geom()
    print(H,A,flush=True)
    rows=[]
    for law,factor in [('soft',.08),('soft',.65),('gap',1),('hard',.01),('hard',.04),('ordered',.3),('ordered',1.3)]:
        for Z in ['1e-4','1e-6','1e-8']:
            t=R(Z);u,w={'soft':(t,t*factor),'gap':(t,t),'hard':(t*factor,t),'ordered':(factor*t*t*A[0]*min(A),t)}[law]
            a=predict(x,u,w)
            b=direct(x,u,w)
            vals=np.column_stack([a[:,0],a[:,1:4].sum(1),np.zeros(5)])
            err=np.max(abs(b.T-vals),axis=0)/(1+np.max(abs(vals),axis=0)+max(abs(a[:,0])))
            print(law,factor,Z,err,flush=True)
            if Z=='1e-6':print(a,b,flush=True)
            rows.append(dict(law=law,factor=factor,t=float(t),u=float(u),w=float(w),exact=b.astype(float).tolist(),projection=a.astype(float).tolist(),scaled=err.astype(float).tolist()))
    return rows
if __name__=='__main__':
    rows=run()
    (root/'results/v14mixed.json').write_text(json.dumps(dict(colors=cols,scope='u*w^2 scaled, average over four azimuths. Projection columns tree, soft lift, hard spectator, soft spectator, its AP piece.',rows=rows),indent=1)+'\n')
