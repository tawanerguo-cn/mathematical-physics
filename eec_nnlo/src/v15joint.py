"""Overlap of the wide-angle two-soft and soft-collinear S1 models.
Four-dimensional local checks; event coefficients stripped of F."""
from v14mixed import geom,ds,split,inv,iv,samples,cols,R,root,np,json,quad
from v13local import mapped,bump,pairs,four,obs
from v13spin import term
from itertools import combinations
def residues(H,A,F,N,f):
    out=np.zeros(2,R)
    for g in range(3):
        a,b=[i for i in range(3) if i!=g]
        T=(2*H[a,b]+H[a,g]**2+H[b,g]**2)/(H[a,g]*H[b,g])
        for i,j in ds:
            E=T/3*(N if g in (i,j) else 2*F-N)*H[i,j]/A[i]/A[j]
            out[0]+=E*(F if g else N)
            out[1]+=E*N/2*(i==0)
    return out
def predict(H,A,r,t):
    tree,common=(iv@np.array([residues(H,A,*v)for v in samples])).T
    zero=tree*0
    hard=tree-common
    s=common*r/(r+t) if t<1 else zero
    p=common*t/(r+t) if r<1 else zero
    return np.stack([tree,hard,s,p,zero,tree-hard-s-p],axis=1)
def direct(s):
    ff,mat=four()
    out=np.zeros((5,6,3),R);flags=[]
    out[:,0]=np.outer(quad(s),obs(s))
    for i,j in combinations(range(5),2):
        for k in range(5):
            if k in (i,j) or 5*s[i,j]>=s[i,k]+s[j,k]:continue
            m,x,y,H=mapped(s,i,j,k)
            a=min(m[l,n]for l,n in pairs)
            if y>=a:continue
            flags.append(f'{i}{j}|{k}')
            l=1 if (i,j)==(0,1) and k in (2,3) else 2 if (i,j,k)==(0,1,4) else 3 if (i,j,k)==(0,4,1) else 4
            Q,G=np.einsum('rcuv,uv->rc',mat,ff(m))
            d=1/(1-x+x*y)+1/(x+(1-x)*y)
            X=x*(1-x)
            q,g,p=np.array([d-R('1.5'),d-2+X,1-2*X])+bump(a,H)*2*y/a*(1-y/a)/(1-y)
            v=Q*q+G*g
            v[3:]+=p*G[1:3]
            out[:,l]+=np.outer((2*v+term(s,i,j,k,m,x,y,H)/3)/s[i,j],obs(m))
    out[:,5]=out[:,0]-out[:,1:5].sum(1)
    return out,flags
def run():
    p,n,H,A=geom();M=min(A)
    data=[]
    for r,t in [('.25','.46'),('.39','1.68'),('1.72','.37'),('2.4','1.8')]:
        r=R(r);t=R(t)
        leading=predict(H,A,r,t)[:,:,None]*obs(H)
        for c in ['1e-4','1e-6','1e-8']:
            w=R(c);x=r*w*M;u=t*w*w*M*A[0]
            s=inv(np.vstack([split(p,x,u/H[0,1],R('.43')),w*n]))/(1+w)
            z,flags=direct(s)
            z*=x*w*w*u
            err=np.max(abs(z-leading)/(1+abs(leading)+np.max(abs(leading[:,0]),axis=0)),axis=(0,2))
            print(r,t,c,flags,err,flush=True)
            if c=='1e-6':print(z[:,:,0],leading[:,:,0],flush=True)
            data.append(dict(r=float(r),t=float(t),w=float(w),pred=leading[:,:,0].astype(float).tolist(),exact=z[:,:,0].astype(float).tolist(),err=err.astype(float).tolist(),flags=flags))
    return data
if __name__=='__main__':
    data=run()
    (root/'results/v15joint.json').write_text(json.dumps(dict(scope='4d, xuw^2 raw S5/12. Errors maximize over three test functions. Last column is RR-S1.',columns=['RR','hard spectators','soft spectator','soft pair','other S1','RR-S1'],colors=cols,rows=data),indent=1)+'\n')
