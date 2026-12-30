"""Exact integration by parts of potentially ill-conditioned finite-part moments."""
from v20backgap12_accel import *
import v20backgap12_accel as ac
import v20backgap12_quad as qa
from v20backgap12_orb import integ
# Active q=-1 at e<=0 denotes the residue; -2 samples at 0, -3 at 1.
def inc(r,j,x=1):
    return (*r[:j],r[j]+x,*r[j+1:])
def put(r,j,x):
    return (*r[:j],x,*r[j+1:])
def reduce_raw(lead,raw,limit=1):
    d=len(lead[0][0][0])
    if not d or not raw:return raw
    # For e<0 the recurrence lowers -e until the sum of remaining deficits <=limit.
    roots=[(2 if m==0 else -3 if m==1 else 0)for m in range(len(lead))]
    todo=[defaultdict(Q)for _ in range(24)]
    out=defaultdict(Q)
    def stage(c,j,p,e,l,t,h):
        if not h:return
        u=list(e);v=list(l);w=0;st=0
        for k in range(d):
            if v[k]==-1:
                if u[k]>0:return
                if u[k]==0:v[k]=-2
                else:st=max(st,-u[k])
            if v[k]==-2:
                if u[k]>0:return
            if v[k]<=-2:
                u[k]=0
            elif u[k]<0:w-=u[k]
        key=c,j,p,tuple(u),tuple(v),t
        if st or w>limit:todo[w][key]+=h
        else:out[key]+=h
    for (c,j,p,e,l,t),h in raw.items():
        if min(e)<0:stage(c,j,p,e,l,t,h)
        else:out[c,j,p,e,l,t]+=h
    for w in range(len(todo)-1,0,-1):
        for (c,j,p,e,l,t),h in todo[w].items():
            if not h:continue
            i=min(range(d),key=lambda u:e[u])
            assert e[i]<0
            q=e[i]

            if l[i]>=0:
                coeff=Q((-1)**l[i],q**(l[i]+1))
                stage(c,j,p,put(e,i,0),put(l,i,-3),t,h*coeff)
            for m,F in enumerate(lead):
                if not p[m] and not (t and roots[m]):continue
                z=inc(p,m)
                for de,coef in F:
                    if not de[i]:continue
                    a=plus(e,de)
                    for r in range(-1,l[i]+1):
                        b=put(l,i,r)
                        y=h*Q(coef*de[i]*(-1)**(l[i]-r),q**(l[i]-r+1))
                        if p[m]:stage(c,j,z,a,b,t,p[m]*y)
                        if t and roots[m]:stage(c,j,z,a,b,t-1,-roots[m]*t*y)
        todo[w].clear()
    return {k:v for k,v in out.items()if v}

@cache
def newnodes(n):
    y,c=nodes(n-2)
    return np.r_[y/(2-y),0.,1.],c
@cache
def newweights(n,e,l):
    if l<=-2:
        x=np.zeros(n);x[-1 if l==-3 else -2]=1
        return x
    return np.r_[integ(e,l,n-2)@newnodes(n)[1],0.,0.]
def kernel(lead,raw,n,use64=False):
    return fastkernel(lead,reduce_raw(lead,raw),n+2,use64)
def setup():
    ac.nodes=qa.nodes=newnodes
    ac.weights=qa.weights=newweights
    ac.fastkernel=kernel
    ac.power.cache_clear()
if __name__=='__main__':
    install(850);setup()
    produce(int(sys.argv[1]),int(sys.argv[2]),[int(x)for x in sys.argv[3].split(',')],sys.argv[4:],prefix='stable')
