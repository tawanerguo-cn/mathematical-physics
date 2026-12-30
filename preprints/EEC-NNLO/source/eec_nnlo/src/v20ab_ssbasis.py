"""Remove all spatial and spin Gram poles from the real SS scalar basis."""
from v20ab_stablemix import *
import math
from flint import fmpz_mpoly_ctx
R=fmpz_mpoly_ctx.get(('g','r','t','l'))
g,r,t,l=R.gens()
d=1-g;s=1-t;h=1-l
alpha=t*(g*s+d*r);beta=t*(g*s+d*(1-r));mass=g*t*t
a1=t*(g+d*r);b1=t*(1-d*r);sh=s*(1-g*t)
mus=2*mass+beta+l*alpha
mes=mus+h*(2*alpha+sh)
E=mass+h*alpha;V=mass+beta+l*(alpha+sh)
def build(src):
    p=stabilize(src,load(src))
    if src=='qs':
        b0=sum(q*w for q,w in zip(ker.born(S,A,B,u),spin(False)))
        p={k:f*S*(1-x)/2 for k,f in p.items()}
        p['const']-=(-2*(1-x)+(1-x)**2/2)/x*b0
    return p
def transform(f):
    Q=math.lcm(*(int(c.denominator) for v,c in f.terms()))
    v=R.from_dict({tuple(map(int,ind)):int(c*Q) for ind,c in f.terms()})
    return v.compose(alpha,beta,mass,l),Q
def extract(p=None):
    if p is None:p=build('qs')
    inspect([p],True)
    out={}
    factors={'t':t,'s':s,'d':d,'l':l,'h':h,'E':E//t,'V':V,'md':mus//t,'me':mes,'a':a1//t,'b':b1//t,'m':g,'k':1+g}
    for k,f in p.items():
        st=time.time()
        n,N=transform(f.n)
        D,Q=transform(f.d)
        count={}
        for name,poly in factors.items():
            j=0
            while True:
                q,err=divmod(D,poly)
                if err:break
                D=q;j+=1
            while j:
                q,err=divmod(n,poly)
                if err:break
                n=q;j-=1
            if j:count[name]=j
        print(k,len(n),n.degrees(),N,Q,len(D),D.degrees(),count,time.time()-st,flush=True)
        assert D.is_constant()
        out[k]=(n*Q,count,N*int(D.leading_coefficient()))
    return out
if __name__=='__main__':
    raw=extract()
    print('top',[(k,len(n)) for k,(n,c,Q) in raw.items()])
