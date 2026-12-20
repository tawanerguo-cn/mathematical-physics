"""Five-dimensional analytic moments of the joint R_P primitive.

Each summand uses one common shape guard outside the two exactly integrated
variables. The guard vanishes in the limit. Arb bounds apply to a finite
moment, not to the infinite sum or its physical accuracy.
"""
from v20sing_rrbound import Bounded,shape,combined,decompose,sphere,dot,Q,arb,ctx,prod,ROOT,time,json,sys
from v20srr_moment import qangle,bratio,direction,weak,primitives
from functools import lru_cache
from itertools import product
from math import comb
CHANNELS=('same','cross','qg')
SHIFT=(Q(1,2),Q(2,5),Q(2,5),Q(1,3),Q(1,4))

def guard(z,pars):
    bx,kx,ky,L,tau=pars
    K=sphere(kx,ky)
    P=bx*bx*(1-z)/z
    mu=(1-tau*tau)/(1+tau*tau)
    value=P*(1-P)**2*L**2*(1-L*L)*(1-mu*mu)/4
    for M in (sphere(Q(0),Q(0)),sphere(bx,Q(0))):
        b=dot(K,M);d=(1-b)/2
        u=1-d+L*L*d;v=1-d-L*L*d
        value*=d
        for sg in (1,-1):
            value*=((mu-sg*b)*(mu*u-sg*v)/4)**2
    assert 0<=value<=1
    return value

def terms(z,level):
    if not(0<z<1 and isinstance(level,int)and level>=0):raise ValueError
    @lru_cache(None)
    def axis(i,l):
        m=1<<l
        scale=bratio(z,l)if i==0 else Q(1)
        out=[]
        for j in range(m):
            add=primitives(Q(j+1,m),i)[0]-primitives(Q(j,m),i)[0]
            out.append(((Q(j)+SHIFT[i])/m*scale,add))
        return out
    eps=Q(1,2**(96+level//100))
    for total in range(max(0,level-4),level+1):
        coeff=(-1)**(level-total)*comb(4,level-total)
        for powers in weak(total,5):
            for t in product(*(axis(i,l)for i,l in enumerate(powers))):
                vals,weights=zip(*t)
                bx,L,u,v,q=vals
                pars=(bx,*direction(u,v),L,q/(1-q))
                d=guard(z,pars)
                cap=max(Q(0),min(Q(1),d/eps-1))
                yield pars,coeff*prod(weights),cap

def primitive(z,p,order):
    data=shape(z,*p)
    out=[]
    for ch in CHANNELS:
        N,D=combined(data,ch)
        val,_=decompose(N,D)
        curve=Bounded(val)
        out.append(curve.value(order))
    return out

def exact(z,level=0,order=176,dps=135,cache=None,verbose=False):
    z=qangle(z)
    if cache is None:cache={}
    start=time.perf_counter()
    with ctx.workdps(dps):
        total=[arb(0)]*3
        mass=arb(0);count=0;guarded=0
        for pars,weight,cap in terms(z,level):
            mass+=weight;count+=1
            if cap<1:guarded+=1
            if not cap:continue
            key=(z,pars,order,dps)
            if key not in cache:
                if verbose:print(count,pars,float(guard(z,pars)),flush=True)
                cache[key]=primitive(z,pars,order)
            for i,x in enumerate(cache[key]):total[i]+=weight*cap*x
        assert mass.contains(1)
        vals=dict(zip([*CHANNELS,'total'],[x.str(38)for x in [*total,sum(total)]]))
        return dict(z=str(z),level=level,count=count,guarded=guarded,order=order,
                    dps=dps,values=vals,seconds=time.perf_counter()-start)

if __name__=='__main__':
    z='1/2'if len(sys.argv)<2 else sys.argv[1]
    last=int(sys.argv[2])if len(sys.argv)>2 else 1
    out=dict(scope='Finite five-dimensional shape moments of the exact r/phi primitive. Intervals include Taylor errors but exclude the outer moment remainder.',rows=[])
    memo={}
    for l in range(last+1):
        t=exact(z,l,cache=memo,verbose=True)
        out['rows'].append(t)
        print(t,flush=True)
        key=str(qangle(z)).replace('/','_')
        (ROOT/'results'/('v20sing_rrmom5_'+key+'.json')).write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
