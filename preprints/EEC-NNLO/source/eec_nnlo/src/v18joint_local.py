"""Common two-soft, triple-collinear stratum, Born, CDR b=0."""
from v14triple import hard,inv,onshell,pi,np,quad,R,cols,json,root,iv,samples
from v17joint_local import density,sharp,four,pairs,obs,mapped,term,combinations
def lift(s,precise=None):
    ff,mat=four()
    # RR, soft-hard with hard spectator, soft pair internal, pair external, soft pair spin, rest
    out=np.zeros((6,5,3),R)
    out[0]=np.outer(quad(s),obs(s))
    for i,j in combinations(range(5),2):
        for k in range(5):
            if k in (i,j):continue
            t,x,y,H=mapped(s,i,j,k)
            a=min(t[l,m]for l,m in pairs)/H
            if y>=a:continue
            Q,G=precise(ff,mat,t) if precise and j==1 and k>=3 else np.einsum('rcuv,uv->rc',mat,ff(t))
            q,g,p=density(x,y,a,H)
            V=2*(Q*q+G*g)
            V[3:]+=2*p*G[1:3]
            h=(2 if k==2 else 3) if j==1 else 1 if i<2 and j==2 and k>=3 else 5
            out[h]+=np.outer(V,obs(t))/s[i,j]
            out[4 if j==1 else 5]+=np.outer(term(s,i,j,k,t,x,y,H),obs(t))/(3*s[i,j])
    return out
def currents(x,y,d,Q,N,f,b=0):
    h=1+b;X=x*(1-x);Y=y*(1-y);V=x+y-2*x*y;J=(x-y)**2
    L=(1-V/2)*(V/d-1)/(X*Y)+h*J/d**2-2/d
    K=1/d-J/d**2
    def ap(U):
        return (N*(1/U-2+U)+f*(1-2*U/h))/d/(1-d)
    return np.array([2*Q**2/(X*Y)+Q*(N*L+2*f*K),Q*(2*Q-N)/(X*Y),
              Q*ap(X),Q*ap(Y),2*Q*(f-h*N/2)/3*(2*(X+2*Y)/(h*d*(1-d))-((y-x+(2*x-1)*d)**2+2*(x-y+(2*y-1)*d)**2)/(d*(1-d))**2),0])
def project(H,x,y,d,F,N,f):
    val=0
    for g in range(3):
        a,b=[i for i in range(3)if i!=g]
        tree=(2*H[a,b]+H[a,g]**2+H[b,g]**2)/(3*H[a,g]*H[b,g])
        val+=tree*currents(x,y,d,F if g else N,N,f)
    return val
def compare(s,r,d,y,ps):
    p=hard();H=inv(p)
    x=y*(1-d)+(1-y)*d+2*np.sqrt(y*(1-y)*d*(1-d))*np.cos(ps)
    t=s*r*d
    ref=iv@np.array([project(H,x,y,d,*v)for v in samples])
    ref=ref.T[:,:,None]*obs(H)
    ss=onshell(p,r,y,s,t,R('.26'),ps)
    exact=lift(ss)*(s*r)**2
    sub=lambda a:a[0]-sum(a[1:])
    scale=1+np.max(abs(ref),axis=(0,1))
    err=np.max(abs(exact-ref)/scale,axis=(1,2))
    suberr=np.max(abs(sub(exact)-sub(ref))/scale)
    print(float(s/r),float(r),float(x),float(ss[0,2]/s),err,suberr,flush=True)
    return dict(s=float(s),r=float(r),x=float(x),y=float(y),d=float(d),psi=float(ps),pred=ref[:,:,0].astype(float).tolist(),full=exact[:,:,0].astype(float).tolist(),err=err.astype(float).tolist(),sub=float(suberr))
def run():
    rows=[]
    for d,y,p in [('.31','.44','1.2'),('.66','.58','2.3'),('.74','.26','1.5')]:
        for a,c in [(1,R(".75")),(2,1),(1,R("1.1"))]:
            for l in (('1e-3','1e-5') if a==2 else ('1e-5','1e-7')):
                r=R(l)**a
                rows.append(compare(r*R(l)**(2*c),r,R(d),R(y),R(p)))
    (root/'results/v18joint_local.json').write_text(json.dumps(dict(colors=cols,scope='NS, b=0, sum S5/12, fixed shape, columns RR hard-soft inner outer spin rest',rows=rows),indent=1)+'\n')
if __name__=='__main__':run()
