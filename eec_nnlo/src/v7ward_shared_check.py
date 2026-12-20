from v7ward_shift import *
from scipy.special import roots_jacobi,beta
def gauss(n,a,b):
 x,u=roots_jacobi(n,b-1,a-1)
 return (x+1)/2,beta(a,b)*u/u.sum()
def reference(h,z,n=44,N=800):
 pa,qa,pu,pv,pt=2*h,2*h-7,4*h-9,2*h+10,-4*h
 alpha,u=gauss(n,pa,qa)
 w,v=gauss(n,pu,pv)
 A=alpha[:,None];W=w[None,:]
 X=1-A;Y=X/(1-z*W*A)
 w0=h*0
 Z=(np.ones_like(Y))
 vals=[Z*0 for _ in range(6)]+[Z]
 c=2*h-4;R=2*h-5
 r=beta(1+np.arange(8192),R)
 m=np.zeros(len(r))
 for i in reversed(range(len(r)-1)):
  m[i]=((i+c+1-h)*m[i+1]+r[i])/(i+c)
 a0=beta(1+np.arange(N),R-1)
 P=Q=Y*0
 l=t=1
 for i in range(N):
  P=P*Y+l;Q=Q*Y+t
  F=P if not i else F*Y+P
  for j,u0 in enumerate((P,Q,F)):
   vals[j]+=u0*a0[i];vals[3+j]+=u0*m[i]
  l*=X*(h+i)/(1+i);t*=X*(h+1+i)/(1+i)
 # reference excludes one (1-alpha),(1-w)
 base=(u[:,None]*v[None,:])*(1-A)*(1-W)*(1-A*W)**-1*(1-A*W*z)**-2*(1-W*z)**pt
 Vals=base*np.asarray(vals)
 vec=[]
 for y in (1,1/z):
  for x in (1,1/W,1/(z*W)):
   fac=A*W/((A-x)*(W-y))
   vec.extend((Vals*fac).sum(axis=(1,2)))
 def get(ex):
  p,q,u,v,t,l,j=ex
  return np.sum(Vals*A**p*X**(q+7)*W**(u+9)*(1-W)**(v-10)*(1-z*W)**t*(1-W*A)**(l+1)*(1-z*A*W)**(j+2),axis=(1,2))
 return np.array(vec),get
def direct(h,z,n=20):
    # Direct 5D Gauss-Jacobi at fixed z. No V-recurrence or dlog matrices.
    alpha,u=gauss(n,2*h+1,2*h-3)
    w,v=gauss(n,4*h-2,2*h)
    al=alpha[:,None];w=w[None,:]
    x=(1-w)/(1-z*w)
    y=w*al
    R=z*x*y;A=x-R;B=y-R;m=1-x-y+R;Z=(R*m/(A*B)).ravel()[:,None]
    U=1-y;V=1-x
    weight=(u[:,None]*v[None,:])/(al**(2*h)*(1-al)**(2*h-4)*w**(4*h-3)*(1-w)**(2*h-1))
    weight*=((x*y)**(2*h)*m**(2*h-1)*(1-z)*w/(1-z*w)**2)/(1-z)**(2*h)
    ut,wu=gauss(n,h-1,h);xi,wx=gauss(n,h-.5,h-.5)
    t,wt=gauss(n,2*h-2,h-2)
    base=(wu[:,None]*wx[None,:]).ravel()/(wx.sum()*beta(h,h)*beta(2*h,h))
    ut=np.repeat(ut,n);xi=2*np.tile(xi,n)-1
    v=Z+ut*(1-2*Z)+2*np.sqrt(ut*(1-ut)*Z*(1-Z))*xi
    L=1-al.repeat(n,axis=1).ravel()[:,None]*(1-v)
    @lru_cache(None)
    def radial(j,g):
        return sum(w*x**(j+1)*(1-x)**(2+g)/(1-x*L) for x,w in zip(t,wt))
    @lru_cache(None)
    def angular(j,p,q,g):
        return ((radial(j,g)*v**q)@(base*ut**p)).reshape(n,n)
    values=[]
    for i,j in a.core.old.residual()[6:]:
        tab,den=a.core.rows(i,j)
        N=den.count(29 if i==1 else 30);D=den.count(30 if i==1 else 29)+1
        total=0.
        for (aa,b,c,M,t0,p,q,g),num,div in tab:
            if i==4:aa,b,p,q=b,aa,q,p
            cf=np.polyval(num[::-1],1-h)/np.polyval(div[::-1],1-h)
            total+=cf*A**(aa-1)*B**b*R**c*m**M*angular(t0,p,q,g)
        values.append(np.sum(weight*total/(U**N*V**D)))
    return np.array(values)
def array(M):
    return np.array(list(map(float,M.entries()))).reshape(M.nrows(),M.ncols())
from hashlib import sha256
from v7ward import ROOT,json
def angular_checks(h,ang):
    from flint import arb as R,ctx
    with ctx.workdps(56):
        alpha=R('.45');Z=R('.57');X=1-alpha;Y=X+alpha*Z
        c=R(2*h-4);b=R(2*h-5);nmax=600;M=4096
        tmp=R(0);src=R(M).gamma()*b.gamma()/(M+b).gamma()
        mom=[None]*nmax
        for i in reversed(range(M)):
            tmp=(((i+c+1-h)*tmp+src)/(i+c)).mid()
            if i<nmax:mom[i]=tmp
            if i:src=(src*(i+b)/i).mid()
        r=[R(0)]*6+[R(1)]
        P=Q0=F=R(0);l=t=R(1);j0=1/(b-1)
        for i in range(nmax):
            P=P*Y+l;Q0=Q0*Y+t;F=F*Y+P
            for j,u0 in enumerate((P,Q0,F)):
                r[j]+=u0*j0;r[3+j]+=u0*mom[i]
            l=l*X*(h+i)/(i+1);t=t*X*(h+1+i)/(i+1)
            j0=j0*(i+1)/(i+b)
        H=float(h)
        ut,wu=gauss(52,H-1,H);xi,wx=gauss(52,H-.5,H-.5)
        t0,wt=gauss(52,2*H-2,H-2)
        UT=ut[:,None];L0=float(Z)
        v=L0+(1-2*L0)*UT+2*np.sqrt(UT*(1-UT)*L0*(1-L0))*(2*xi-1)
        w0=wu[:,None]*wx[None,:]/(wx.sum()*beta(H,H-1)*beta(2*H,H))*(2*H-1)/(H-1)
        @lru_cache(None)
        def radial(j,g):
            return sum(w*x**(j+1)*(1-x)**(2+g)/(1-x*(1-float(alpha)*(1-v))) for x,w in zip(t0,wt))
        def ref(j,p,q,g):return np.sum(radial(j,g)*UT**p*v**q*w0)
        err=[]
        for key in sorted(ang):
            val=sum(R(k(1-h))*alpha**da*X**dx*(Z/Y)**dz*((1-Z)*X/Y)**dt*(X/Y)**db*r[s]
                for (da,dx,dz,dt,db,s),k in a.reduce_angle(*key).items())
            err.append(abs(float(val)/ref(*key)-1))
        return max(err)
def digest(row):
    return sha256(json.dumps([[k,v.row()]for k,v in sorted(row.items())],separators=(',',':')).encode()).hexdigest()
def rank_test(rows,h,z,p):
    T,C=coefficients(rows,h,z,p)
    assert all(T.nonsingular) and C.rank()==8
    return dict(h=h,z=z,p=p,rank=C.rank(),dets=list(map(int,T.nonsingular)),
                projection_hash=sha256(str(C).encode()).hexdigest())
def run():
    out,n,s=a.all_channels()
    supports=sorted(set(k[:7]for data in out.values() for k in data))
    classes=defaultdict(list)
    for key,row in out.items():classes[digest(row)].append(key)
    print('unique',len(classes),list(classes.values()),flush=True)
    h=QQ(623,100);z=QQ(1,2)
    T,C=coefficients(out,h,z)
    assert len(classes)==8 and C.rank()==8
    pred=[]
    for n0,N in [(36,420),(56,1550)]:
        vec,get=reference(float(h),float(z),n0,N)
        err={ex:max(abs(array(T.integral(ex))@vec/get(ex)-1)) for ex in supports}
        v0=array(C)@vec
        val=direct(float(h),float(z),16 if n0==36 else 26)
        er=abs(v0/val-1)
        pred.append(dict(n=n0,N=N,gauss=(16 if n0==36 else 26),
            max_relative_transfer=max(err.values()),worst_index=max(err,key=err.get),
            common_vector=vec.tolist(),CDR_pred=v0.tolist(),CDR_direct=val.tolist(),
            worst_relative=max(er)))
        print(pred[-1]['max_relative_transfer'],max(er),flush=True)
    data=dict(h=str(h),z=str(z),input_rows=n,angular_count=len(s),angular_check=angular_checks(h,s),
        cdr_order=list(out),classes=dict(classes),projected_rows=sum(map(len,out.values())),
        energy_shifts=len(supports),rank=C.rank(),bounds=[[min(v[i]for v in supports),max(v[i]for v in supports)]for i in range(7)],
        rational_projection_hash=sha256(str(C).encode()).hexdigest(),
        proof=[rank_test(out,231,117,1000003),rank_test(out,703,8921,1000033)],
        comparisons=pred)
    (ROOT/'results/v7ward_shared.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':run()
