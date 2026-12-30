"""Weight <= 4 GPL transport for the X subchannel, with explicit FP boundaries.
Arb rectangles include a coefficient majorant for the truncated series tails.
"""
from ex3_basis import *

def transfer(poles,mat,base,step,nmax,initial=None,target=None,sing=None):
    """Triangular Frobenius recursion, normal or reversed at a tangent."""
    geom={};tails=[];bounds={}
    ratios=[None if k==sing else step/(q-base) for k,q in enumerate(poles)]
    assert all(abs(c)<1 for c in ratios if c is not None)
    geometric=[None if c is None else abs(c)/(1-abs(c)) for c in ratios]
    logstep=abs(step).log() if sing is not None else arb(0)
    rows=[];values=[];null=acb(0)
    for i,row in enumerate(mat):
        deg=max((len(rows[j])-1+(k==sing) for j,k,b in row),default=0) if sing is not None else 0
        y=[[null]*(nmax+1) for _ in range(deg+1)]
        tail=[arb(0)]*(deg+1)
        for j,k,b in row:
            ab=abs(b)
            if k==sing:
                for d,v in enumerate(rows[j]):
                    tail[d]+=ab*tails[j][d]
                    y[d+1][0]+=b*v[0]/(d+1)
                    u=y[d]
                    for n in range(1,nmax+1):u[n]+=b*v[n]
            else:
                for d,v in enumerate(rows[j]):
                    key=(j,k,d)
                    if key not in geom:
                        c=ratios[k];s=null;seq=[]
                        for t in v[:-1]:
                            s=(s-t)*c
                            seq.append(s)
                        geom[key]=seq
                        bounds[key]=geometric[k]*(abs(s-v[-1])+tails[j][d])
                    tail[d]+=ab*bounds[key]
                    u=y[d]
                    if b==1:
                        for n,a in enumerate(geom[key],1):u[n]+=a
                    elif b==-1:
                        for n,a in enumerate(geom[key],1):u[n]-=a
                    else:
                        for n,a in enumerate(geom[key],1):u[n]+=b*a
        for d in range(deg,-1,-1):
            u=y[d]
            if d<deg:
                tail[d]+=(d+1)*tail[d+1]
                high=y[d+1]
                for n in range(1,nmax+1):u[n]=(u[n]-(d+1)*high[n])/n
            else:
                for n in range(1,nmax+1):u[n]=u[n]/n
            tail[d]=tail[d]/(nmax+1)
        tails.append(tail)
        val=null;err=arb(0)
        for part,bound in zip(reversed(y),reversed(tail)):
            val=val*logstep+sum(part,null)
            err=err*abs(logstep)+bound
        box=arb(0,err.upper())
        val+=acb(box,box)
        if target is not None:
            y[0][0]=target[i]-val
        else:
            y[0][0]=initial[i]
        values.append(val+y[0][0])
        rows.append(y)
    return values,rows

def reach(pts,mat,P,init,e,nmax,ratio,arc=0,trace=False):
    """Transport from P to endpoint e via an optional detour in the upper half-plane."""
    sig=next(k for k,h in enumerate(pts) if h==e)
    def radius(x,skip=None):
        return min(float(abs(h-x)) for k,h in enumerate(pts) if k!=skip)
    x=acb(P);t=acb(e)+(1-2*e)*arb(ratio*radius(e,sig))
    route=[x+acb(0,arc),t+acb(0,arc),t] if arc else [t]
    for dst in route:
        for j in range(500):
            gap=dst-x
            r=radius(x)*ratio
            if r==0:raise ArithmeticError('route hits a pole')
            last=float(abs(gap))<=r
            y=dst if last else x+gap*r/abs(gap)
            if trace:print('step',complex(x),complex(y),time.time(),flush=True)
            init,_=transfer(pts,mat,x,y-x,nmax,initial=init)
            x=y
            if last:break
        else:raise ArithmeticError('too many steps')
    step=t-e
    _,rows=transfer(pts,mat,acb(e),step,nmax,target=init,sing=sig)
    return rows,step

def rho_values(P,Q,V,M,W,nmax,ratio,trace=False):
    pts=[];index={}
    def k(h):
        v=h.val(P,Q,0,0)
        if v not in index:index[v]=len(pts);pts.append(acb(v))
        return index[v]
    mat=[[(j,k(h),n) for (j,h),n in row.items()] for row in rho_basis(M)]
    mid=fmpq(1,2)
    init=list(map(acb,angular_seed(V,P,Q,mid)))
    slots={}
    for t,i,b in W:
        if t=='I':
            slots[i,b]=len(mat)
            mat.append([(i,k(b),1)])
            init.append(acb(0))
    assert all(x.is_finite() for x in init)
    ends=[]
    for e in (0,1):
        rows,_=reach(pts,mat,mid,init,e,nmax,ratio,trace=trace)
        ends.append([x[0][0] for x in rows])
    return [ends[b][i] if t=='E' else ends[1][slots[i,b]]-ends[0][slots[i,b]] for t,i,b in W]
@lru_cache(None)
def bundle():return read_stack()
def solve(z,nmax=64,ratio=.36,arc=.2,anchor=None,trace=False):
    if not 0<ratio<1 or nmax<8:raise ValueError("ratio must be in (0,1) and nmax >= 8")
    if not arc:raise ValueError("use a nonzero p detour")
    V,M,W,N,tabs=bundle()
    z=Q(z);S=System(z,W,N,tabs)
    pts,mat=S.numerical()
    P=Q(anchor) if anchor else max((fmpq(k,20) for k in range(5,16)),key=lambda p:min(float(abs(x-p)) for x in pts))
    if not 0<P<1 or any(k.contains(P) for k in pts):raise ValueError("p anchor must be regular and in (0,1)")
    Y=(1-P)/(1-z*P)
    if trace:print('base',P,Y,'points',list(map(complex,pts)),flush=True)
    init=rho_values(P,Y,V,M,W,nmax,ratio,trace)+[acb(0)]*2
    ans=[acb(0),acb(0)]
    for e in (0,1):
        rows,step=reach(pts,mat,P,init,e,nmax,ratio,arc,trace)
        for t,A in enumerate(S.edges(e)):
            edge=rows[len(W)+t][0][0]
            for i,seq in A.items():
                edge+=sum((c*rows[i][0][k]/step**k for k,c in enumerate(seq)),acb(0))
            ans[t]+=(2*e-1)*edge
    B,L=ans
    return B,L,2*(L-10*B/3)/3

def evaluate(z,L=0,dps=25):
    """Real Arb enclosures of the additive CF^2 f, CF CA f coefficients.

    z and L are taken as exact decimals or fractions. dps sets an absolute
    tolerance for the two radii. Use flint.ctx.workdps to display more digits.
    """
    z,L=Q(z),Q(L)
    if not 0<z<1 or dps<1:raise ValueError('need 0<z<1 and dps>=1')
    extra=max(0,len(str(z.q))-len(str(min(z.p,z.q-z.p))))
    for trial in range(4):
        nd=int(dps+50+10*extra+35*trial)
        n=int(2*dps+30+10*extra+45*trial)
        with precision.workdps(nd):
            B,T,C=solve(z,n,.32)
            X=C-4*L*B/3
            if not X.imag.contains(0):raise ArithmeticError('non-real physical branch')
            if X.is_finite() and 2*X.real.rad()<arb(10)**(-dps):
                return -2*X.real,X.real
    raise ArithmeticError('target precision was not obtained')

if __name__=='__main__':
    import sys
    precision.dps=80
    t=time.time()
    print(solve(sys.argv[1],int(sys.argv[2]),trace=True));print('elapsed',time.time()-t)
