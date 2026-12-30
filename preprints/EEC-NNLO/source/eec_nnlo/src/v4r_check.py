"""Independent deterministic angular cubature using unreduced CDR kernels,
plus an independent (y,alpha) energy integration in a convergent dimension.
"""
import numpy as np
from scipy.special import roots_jacobi,beta,gamma
from v4r_eval import ROOT,json,exact,getpairs,acb,ctx
import cdrq5 as q

def jac(n,a,b):
    x,w=roots_jacobi(n,b-1,a-1)
    return (1+x)/2,w*beta(a,b)/w.sum()
def cosine(h,n=3):
    x,w=roots_jacobi(n,h-1.5,h-1.5)
    return x,w/w.sum()
def charge(k):
    r,s=map(int,k.split('_'))
    return int(q.weights(r,s)[1])/128
def direct(x,y,z,D,mixed=False,order=16,both=False,fixed_t=None):
    h=(D-2)/2
    # M=345 frame with p5 polar axis, then boost into the 34 rest frame.
    dims=([jac(order,2*h-3,1),jac(order,h-2,1)] if mixed else [jac(6,2*h-2,h-2),jac(5,h-1,h)])+[jac(5,h-1,h-1),
          cosine(h),cosine(h),cosine(h-.5)]
    if both:dims=[jac(5,2*h-2,h-2),jac(order,h-1,h),jac(3,h,h),cosine(h,order),cosine(h),cosine(h-.5)]
    if fixed_t is not None:
        dims=[([fixed_t],[1.]),jac(order,h-1,h),jac(4,h-1,h-1),cosine(h,order),cosine(h),cosine(h-.5)]
        dims[0]=tuple(map(np.array,dims[0]))
    idx=np.indices([len(v) for v,_ in dims]).reshape(len(dims),-1)
    t,u,k,cs,c1,c2=[v[i] for (v,w),i in zip(dims,idx)]
    w=np.prod([p[i] for (v,p),i in zip(dims,idx)],axis=0)
    if mixed:
        # Duffy sectors in (1-t,1-u) cancel the s134 pole.
        a,b=t,u
        t=1-np.r_[a,a*b]
        u=1-np.r_[a*b,a]
        w=np.tile(w*a**3*b**2,2)*(t**(2*h-1)*u**(h-1))
        k,cs,c1,c2=(np.r_[v,v] for v in (k,cs,c1,c2))
        w*=k*(1-k)/(beta(2*h,h)*beta(h,h)**2)
    else:w*=t**2*(1-t)**2*u*k*(1-k)/(beta(2*h,h)*beta(h,h)**2)
    R=z*x*y;m=1-x-y+R;A=x-R
    B=y-R;E=m*R/A;C=B-E
    if fixed_t is not None:w*=beta(2*h,h)/(t**2*(1-t)**2)
    elif both:w/=k*(1-k)
    sn=np.sqrt((1-cs**2)*(1-c1**2))
    f=np.sqrt(u*(1-u))
    L=C*u+E*(1-u)+2*np.sqrt(C*E)*f*cs
    def split(P,H,I):
        e=P-t*H
        d=(e-2*(1-t)*H)*(2*k-1)+4*np.sqrt((1-t)*k*(1-k))*I
        return (e+d)/2,(e-d)/2,t*H
    sa=split(A,A*u,A*f*c1)
    sb=split(B,L,((C-E)*f+np.sqrt(C*E)*(1-2*u)*cs)*c1+np.sqrt(C*E)*sn*c2)
    S=[np.full_like(t,R),*sa,*sb,m*(1-t),m*t*k,m*t*(1-k)]
    if x<y:S=[S[i] for i in (0,4,5,6,1,2,3,7,8,9)]
    if both:w*=L/(B*u+L)
    keys=[((2 if x<y else 3) if mixed else (5 if x<y else 0),s) for s in range(6,16)]
    if mixed:keys.append((2,5) if x<y else (0,3))
    if fixed_t is not None:
        from v4r_sector import residual
        keys=residual()
    elif both:keys=[(0,5)]
    if both:
        # Only selected pairs are needed in the two-axis cubatures.
        from math import prod
        from functools import lru_cache
        @lru_cache(None)
        def ip(i,j):
            return sum(f*g*S[q.PAIRS.index(tuple(sorted((a,b))))] for a,f in q.V[i] for b,g in q.V[j] if a!=b)
        def prop(mask):
            return sum(v for (i,j),v in zip(q.PAIRS,S) if mask>>i&1 and mask>>j&1)
        data=q.load()
        P={}
        for i,j,o,mom,sign,d,weight in data['pairs']:
            if (i,j) not in keys:continue
            val=sum(n*D**power*prod(ip(mom[a],mom[b]) for a,b in p) for power,p,n in data['kernels'][o])
            P[i,j]=sign*val/prod(map(prop,d))
    else:P=q.numeric(S,D,pairs=True)
    return {f'{r}_{s}':np.dot(P[r,s],w)*charge(f'{r}_{s}') for r,s in keys}
def reduced(rows,x,y,z,h):
    # x and y may be arrays. No (w,p,q) simplex transformation here.
    R=z*x*y;m=1-x-y+R;A=x-R
    E=m*R/A;C=y-R-E;U=1-y;V=1-x
    # Reconstruct z^l A^I C^c E^e m^M R^r using AE=mR.
    e=1-h
    res=0
    for (l,j,ai,bi,di,n,v),num,den in rows:
        c=np.polyval(num[::-1],e)/np.polyval(den[::-1],e)
        assert j==ai+bi-1-l-n
        res+=c*A**(ai-1-l)*R**l*C**(di-1-l)*m**bi/(U**n*V**v)
    return res
def energy(rows,grid,h,N=160):
    e=1-h
    norm=(np.exp(np.euler_gamma*e)*gamma(h)/gamma(2*h))**3*beta(2*h,h)/(2*h*beta(h,h))
    ans={k:[] for k in rows}
    a,wa=jac(N,2*h,2*h-3)
    y,wy=jac(N,2*h,4*h-3)
    a=a[:,None]
    for z in grid:
        x=(1-y)*a/(1-z*y)
        m=(1-y)*(1-a)
        wt=(x*y)**(2*h)*m**(2*h-1)*(1-y)/(1-z*y)*norm*(z*(1-z))**(h-1)
        wt*=wa[:,None]*wy/(a**(2*h-1)*(1-a)**(2*h-4)*y**(2*h-1)*(1-y)**(4*h-4))
        for k,r in rows.items():ans[k].append(np.sum(wt*reduced(r,x,y,z,h)))
    return ans
def check():
    rows=getpairs()
    hcheck=[]
    for D in (7,8,10):
        for x,y,z in [(.62,.27,.38),(.27,.62,.38),(.41,.49,.78),(.77,.22,.96)]:
            vals=direct(x,y,z,D)
            errs={}
            for k,val in vals.items():
                v=reduced(rows[k],x,y,z,(D-2)/2)
                errs[k]=abs(val-v)/(1+abs(v))
            hcheck.append(dict(x=x,y=y,z=z,D=D,max_change=max(errs.values())))
    print('angular',max(r['max_change'] for r in hcheck),flush=True)
    grid=(ROOT/'data/nine_z.txt').read_text().split()
    vals=energy(rows,list(map(float,grid)),3)
    ctx.dps=44
    refs=exact(acb(-2),grid,15000,175)
    prev=json.loads((ROOT/'results/mi3_extra_check.json').read_text())
    out=[]
    for i,z in enumerate(grid):
        err={}
        cross={}
        for k in rows:
            x=float(refs[k][i].real)
            err[k]=abs(vals[k][i]/x-1)
        for j in range(1,4):
            # The older table omits colour and off-diagonal multiplicity.
            v=acb(prev[i]['ref'][f'PPa_B3_T{j}'])
            cross[j]=float(abs(refs[f'5_{j+12}'][i]/v+1))
        out.append(dict(z=z,D=8,worst=max(err,key=err.get),max_relative=max(err.values()),mi3_delta=max(cross.values())))
    print('energy',max(r['max_relative'] for r in out),'mi3',max(r['mi3_delta'] for r in out))
    (ROOT/'results/v4r_check.json').write_text(json.dumps(dict(angular=hcheck,energy=out),indent=2)+'\n')
if __name__=='__main__':check()
