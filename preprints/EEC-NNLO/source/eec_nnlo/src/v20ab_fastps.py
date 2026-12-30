"""All-virtuality PS real-emission density, no spin or angular Gram poles."""
from v20ab_pscontract import *
from v20ab_rrnode import node,ctx
from functools import lru_cache
def powfast(x,n):
    if n<0:return 1/powfast(x,-n)
    if n==0:return 1
    if n==1:return x
    y=powfast(x*x,n//2)
    return x*y if n%2 else y
def mother(chi,dep,lift=None):
    z=np.maximum(1-chi,0)
    r=np.sqrt(np.maximum(z,.001))
    f=(np.log1p(r)-np.log(chi)/2)/r
    for j in range(dep):f=(f-1/(2*j+1))/np.maximum(z,.001)
    mask=z<.18
    if np.any(mask):
        p=z[mask];a=0
        for j in range(22,-1,-1):a=a*p+1/(2*(j+dep)+1)
        f[mask]=a
    if lift is None:L=-.5/np.maximum(z,1e-24)**(dep+.5)
    else:
        m,damp=lift
        c=[1]
        for i in range(1,m+1):c.append(c[-1]*(i-1+dep+.5+damp)/i)
        a=0
        for j in reversed(c):a=a*chi+j
        L=-.5*a*z**damp
    return f,L

def density(b,e,eta,lift=None,z=None):
    z0=.5 if z is None else z
    M=e['M']
    par=[v.reshape(tuple(len(v) if i==j else 1 for j in range(4))) for i,v in enumerate(eta)]
    rad=[prod(p**r[i] for p,r in zip(par,M)) for i in range(4)]
    jac=det(tuple(map(tuple,M)))*prod(rad)/prod(par)/prod((1+r)**2 for r in rad)
    (w,ow),(v,ov),(t,s),(x,y)=[(1/(1+r),r/(1+r)) if bit else (r/(1+r),1/(1+r)) for r,bit in zip(rad,b)]
    g=w*v;d=ow+w*ov;R=s+t*d;S=s*R
    W=w+ow*ov*z0;B=ow*(1-z0+z0*v);C=ov*(z0+(1-z0)*w)
    D=s+t*B;X=S/D;M2=(1-z0)*w+z0*v
    a=(g*D+s*C)/D;bb=(B+s*g)/D
    u=t*t*g;A=t*X*W;beta=t*(B*(s+t*R)+s*s*g)/D;G=t*t*S*B*C/D**2
    pre=jac*g*d*S**2/(4*t**4*X**6*D**3*M2**8)
    atoms=dict(t=t,s=s,R=R,l=x,h=y,D=D,a=a,b=bb,k=1+g,A=X*W,X=X,m=g)
    lines={}
    for pref,l,h in [('qp',x,y),('gp',y,x)]:
        V=t*bb+l*X
        E=t*g+h*X*W
        dD=u*V;dE=t*E
        c=beta+l*A
        mD=u+c/2;mE=mD+h*(A+S/2)
        cs=dD+h*A*mD+h*S*(u+l*A)/2
        co=u*u+u*c+(beta*beta+(l*A)**2)/2+l*G+h*A*mD+h*S*t*bb/2
        lines[pref]=mD,mE,dD,dE,cs,co,u+l*A,t*bb+h*X
        atoms.update({pref+'md':2*mD/t,pref+'me':2*mE,pref+'V':V,pref+'E':E})
        if pref=='gp':atoms['cs']=2*cs/t
    vals={}
    for k,p,rec in contracted(b,e,eta,z):
        den=float(rec['Q'])*prod(powfast(atoms[k[:2]+name if name in ('E','V','md','me') else name],q) for name,q in rec['den'].items())
        den=den*prod(powfast(1+r,q) for r,q in zip(rad,rec['odds']))
        vals[k]=p*pre/den
    F=vals.pop('qpconst')+vals.pop('gpct')
    logs=[np.zeros_like(F) for _ in range(4)]
    def acc(name,v):
        for i,h in enumerate(e['rates'][name]):
            if h:logs[i][...] += v*h
    for pref in ('qp','gp'):
        Q=pref=='qp'
        mD,mE,dD,dE,cs,co,D0,E1=lines[pref]
        rates={'L24':(t*a)**2/dE,'L26':(t*bb)**2/dD}
        if not Q:rates.update(L23=D0**2/dD,L27=E1**2/dE)
        for name,p in rates.items():
            c=vals.pop(pref+name)
            F+=c*np.log(p)
            acc(pref+name,c)
        for key,name,chi,mu,dep in [('S4','E',dE/mE**2,mE,2 if Q else 0),
                                    ('S6','D',dD/mD**2,mD,3 if Q else 2),
                                    ('J4161','opposite',dD*dE/co**2,co,0)]:
            f,L=mother(chi,dep,lift)
            c=vals.pop(pref+key)/powfast(mu,2*dep+1)
            F+=c*f
            acc(pref+name,c*L)
        if not Q:
            chi=dD*dE/cs**2
            f0,L0=mother(chi,0,lift)
            f1,L1=mother(chi,1,lift)
            j11=vals.pop('gpJ3141')
            j12=vals.pop('gpJ3142')
            j21=vals.pop('gpJ3241')
            # muD/(cs*dD) in J21 is already part of gpct.
            a0=j11/cs
            a1=(j12*(mD-mE*dD/cs)+j21*(mE-mD*dE/cs))/cs**2
            F+=j12*mE/(cs*dE)+a0*f0+a1*f1
            acc('gpsame',a0*L0+a1*L1)
    assert not vals
    return F,logs,u

def compare(indices=None,point=(.378,.481,.524,.613),verbose=False,z=None):
    errors=[]
    with ctx.workdps(94):
        for j,(b,e) in enumerate(charts()):
            if indices is not None and j not in indices:continue
            val=np.array(point)[:,None]
            a,d,u=density(b,e,val,z=z)
            rad=np.prod(val**np.array(e['M']),axis=0)
            w=np.exp(np.linalg.solve(np.array(e['M']).T,np.log(2*rad/(1+rad))))
            jac=np.prod(w/val[:,0]) / np.prod(1+rad)
            for shift in [[0]*4,[1,-2,3,-4]]:
                v,f=node('PS','.5' if z is None else str(z),b,e['M'],w,shift)
                t=float((a+sum(k*l for k,l in zip(d,shift))).item())
                r=float(f)*jac
                errors.append((abs(t-r)/(1+abs(r)),j,b,e['M'],t,r))
                if verbose:print(j,t,r,errors[-1][0],flush=True)
    print(max(errors),flush=True)
    return max(errors)
if __name__=='__main__':compare([0,12,24,32,44,68,76,110,120,132],verbose=True)
