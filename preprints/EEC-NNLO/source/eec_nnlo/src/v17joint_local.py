"""On-shell diagnostics of invariant cut and its mixed homogeneous limit."""
from v13spin import four,pairs,obs,mapped,term,combinations,R,np,split,inv,sample
from v14mixed import geom,branches,ds,permutations,kernel,iv,samples,root,json,cols,pi
from v14quad import quad
from scipy.special import spence
d0=np.array([-1.5,-R(11)/6,R(2)/3])
c0=np.array([1,1,0])
def compensation(a,H,small=False):
    soft=(np.log(a)**2+2*spence(1-float(a))) if a<=.5 else pi**2/6
    if small:soft=np.log(a)**2
    return c0*soft+d0*((0 if small else a)-np.log(a*H))
def sharp(x,y):
    X=x*(1-x)
    def orient(t):
        return (1 if t>y else .5 if t==y else 0)/t
    return np.array([-1.5,-2+X,1-2*X],R)+c0*(orient(x*(1-y))+orient((1-x)*(1-y)))
def density(x,y,a,H):
    return sharp(x,y)+2*y/a*(1-y/a)/(1-y)*compensation(a,H)
def lift(s):
    ff,mat=four()
    # contributions: soft merge, hard merge with hard or soft spectator, rest, spin
    out=np.zeros((5,5,3),R)
    for i,j in combinations(range(5),2):
        for k in range(5):
            if k in (i,j): continue
            t,x,y,H=mapped(s,i,j,k)
            a=min(t[l,m]for l,m in pairs)/H
            if y>=a:continue
            Q,G=np.einsum('rcuv,uv->rc',mat,ff(t))
            q,g,p=density(x,y,a,H)
            V=2*(Q*q+G*g)
            V[3:]+=2*p*G[1:3]
            h=0 if j==4 else 1+(k==4) if j==1 else 3
            out[h]+=np.outer(V,obs(t))/s[i,j]
            out[-1]+=np.outer(term(s,i,j,k,t,x,y,H),obs(t))/(3*s[i,j])
    return out
def approx(H,A,x,u,w,F,N,f):
    out=np.zeros(4,R)
    m=min(A)
    for g in range(3):
        Q=N if g==0 else F
        a,b=[i for i in range(3)if i!=g]
        T=(2*H[a,b]+H[a,g]**2+H[b,g]**2)/(3*H[a,g]*H[b,g])
        def col(i,j):return N if g in (i,j) else 2*F-N
        def pol(q,g0,p):return F*q if g else N*g0+f*p
        p=pol(*kernel(x,0))
        for i,j in ds:
            E=T*col(i,j)*H[i,j]/(A[i]*A[j])
            out[0]+=E*p
            for P,C,Y in branches(Q,x,F,N,f):
                for r,l in ([(x,(Q+P-C)/(2*Q)),(1-x,(Q+C-P)/(2*Q))]if i==0 else [(1,1)]):
                    if w*min(r*A[i],A[j])<u:out[1]+=E*l*Y
            if u<w*m:
                z=u/(w*m)
                for k in (1,2):
                    h=H[0,k]
                    W=(col(0,k)-N*((0,k)==(i,j)))/(2*Q)
                    out[2]+=E*W*(p+2*z*(1-z)*pol(*compensation(w*m/h,h,True)))
            a=m/A[0];h=u+w*A[0];y=u/h
            if i==0 and y<a:
                out[3]+=E*N/(2*Q)*(1-y)**2*pol(*density(x,y,a,h))
    return out
def check(u,w,x,direction):
    p,n,H,A=geom()
    if direction!=0:
        p=p[[direction,0,3-direction]]
        M=inv(np.vstack([p,n]))
        H,A=M[:3,:3],M[:3,3]
    pred=iv@np.array([approx(H,A,x,u,w,*t) for t in samples])
    pred=np.column_stack([pred,np.zeros((5,2))]).T[:,:,None]*obs(H)
    val=[]
    for phi in range(4):
        s=inv(np.vstack([split(p,x,u/H[0,1],R('.24')+phi*pi/2),w*n]))/(1+w)
        val.append(np.concatenate([np.outer(quad(s),obs(s))[None],lift(s)])*u*w**2)
    v=np.mean(val,axis=0)
    scale=1+np.max(abs(pred[0]),axis=0)+np.max(abs(pred),axis=(0,1))
    err=np.max(abs(pred-v)/scale,axis=(1,2))
    residue=lambda a:a[0]-sum(a[1:])
    sub=np.max(abs(residue(pred-v))/scale)
    print(float(u/w),direction,float(w),err,sub,flush=True)
    return dict(u=float(u),w=float(w),x=float(x),direction=direction,scaled=err.astype(float).tolist(),residue_error=float(sub),direct=v[:,:,0].astype(float).tolist(),pred=pred[:,:,0].astype(float).tolist())
def single():
    tests=[]
    for r in map(R,['1e-5','1e-7','1e-9']):
        for lab,x,y in [('collinear',R('.39'),r),('soft',R(2)*r,r),('softcollinear',r,r*r)]:
            if lab=='softcollinear' and r<1e-8:continue
            s=inv(split(sample(),x,y,R('.77')))
            v=np.outer(quad(s),obs(s))
            err=np.max(abs(v-sum(lift(s)))/(1+abs(v)))
            tests.append(dict(r=float(r),lab=lab,err=float(err)))
    print(tests,flush=True)
    return tests
def run():
    arr=[]
    for direction in [0,2]:
        for w in map(R,['1e-5','1e-7','1e-9']):
            for ratio in map(R,['.04','.16','.23','.54','1.3']):
                arr.append(check(w*ratio,w,R('.39'),direction))
            arr.append(check(w*w*R('.28'),w,R('.39'),direction))
    a=single()
    (root/'results/v17joint_local.json').write_text(json.dumps(dict(colors=cols,scope='NS 120/12 tree, 4d, average over four rotations in mixed limit. Rows RR, soft merge, hard pair with hard, soft spectator, rest, spin. Max scaled over three smooth weights. Unweighted arrays shown.',mixed=arr,single=a),indent=1)+'\n')
if __name__=='__main__':run()
