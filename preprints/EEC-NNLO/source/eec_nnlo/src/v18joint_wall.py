"""The d=1-O(r) extra layer associated with a mapped, collinear soft pair."""
from v18joint_local import *
from v17joint_local import compensation
def precise(ff,mat,t):
    # The mapped small edge scales as r^4. Combine 4-parton traces before rounding.
    from mpmath import mp
    from fractions import Fraction
    with mp.workdps(55):
        def exact(a):
            v=Fraction(float(a)).limit_denominator(10000)
            assert abs(float(v)-a)<1.e-13
            return mp.mpf(v.numerator)/v.denominator
        u=np.vectorize(lambda z:mp.mpf(str(z)),otypes=[object])(t[ff.idx])
        d=ff.sums.astype(int)@np.vstack([np.ones(len(u),int),u.T])
        den=np.prod(d[ff.den],axis=1)
        w=1
        for m,v in zip(ff.mon,u.T):
            w=w*np.array([v**int(j) for j in range(1+max(m))])[m]
        f=ff.proj.astype(int)@((np.vectorize(exact,otypes=[object])(ff.p.toarray())@w)/den)
        out=np.vectorize(exact,otypes=[object])(mat.reshape(10,-1))@f.ravel()
        return np.array([str(z)for z in out],R).reshape(2,5)
def asym(H,y,ps,r,S,lam,F,N,f):
    Y=y*(1-y);O=np.zeros(6,R)
    for g in range(3):
        i,j=[k for k in range(3)if k!=g]
        T=(2*H[i,j]+H[i,g]**2+H[j,g]**2)/(3*H[i,g]*H[j,g])
        Q=N if g==0 else F
        P=N*(1/Y-2+Y)+f*(1-2*Y)
        O[2]+=T*Q*P
        O[4]+=T*(1+2*int(lam>1))*2*Q*(f-N/2)/3*(2*Y-4*Y*np.cos(ps)**2)
        if lam>1:
            for k in (1,2):
                c=N if g in (0,k) else 2*F-N
                _,G,A=compensation(S*lam/H[0,k],r*H[0,k],True)
                O[3]+=T*c/2*(P+2/lam*(1-1/lam)*(N*G+f*A))
    return O
def check(y,ps,r,lam):
    H=inv(hard());S=r**3
    d=1-lam*r
    ss=onshell(hard(),r,y,S,r*d*S,R('.26'),ps)
    ss[0,1]=ss[1,0]=r*d*S
    ss[0,2]=ss[2,0]=S*(y*(1-d)+(1-y)*(1-r)*d+2*np.sqrt(y*(1-y)*d*(1-d)*(1-r))*np.cos(ps))
    ss[1,2]=ss[2,1]=S-ss[0,1]-ss[0,2]
    ref=iv@np.array([asym(H,y,ps,r,S,lam,*v)for v in samples])
    ref=ref.T[:,:,None]*obs(H)
    exact=lift(ss,precise)*(S*r)**2*(1-d)
    sub=lambda a:a[0]-sum(a[1:])
    scale=1+np.max(abs(ref),axis=(0,1))
    err=np.max(abs(exact-ref)/scale,axis=(1,2))
    suberr=np.max(abs(sub(exact)-sub(ref))/scale)
    print(float(r),float(lam),err,suberr,flush=True)
    return dict(lam=float(lam),r=float(r),y=float(y),psi=float(ps),pred=ref[:,:,0].astype(float).tolist(),full=exact[:,:,0].astype(float).tolist(),err=err.astype(float).tolist(),sub=float(suberr))
if __name__=='__main__':
    rows=[check(R('.33'),R('.52'),R(v),R(a))for a in ('.5','1.42','2.25')for v in ('1e-3','1e-5','1e-7')]
    (root/'results/v18joint_wall.json').write_text(json.dumps(dict(colors=cols,scope='NS, b=0, d=1-lambda r, S=r^3. Columns RR, HS, AP internal, AP external, spin, rest.',rows=rows),indent=1)+'\n')
