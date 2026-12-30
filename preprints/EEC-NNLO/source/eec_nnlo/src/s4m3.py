"""Global-map vector singlet RV4 + integrated RR, Gs part only.
No finite loop F, subtracted RR, contact terms, or charge/color factor.
"""
from phase_mom3 import *
from poly_rr3 import gfun
from singlet_born import numerator
from singlet_rr3 import angles
import time,sys
a,b,c,d,e,f=ctx(4).gens()
x=(a+b+c,a+d+e,b+d+f,c+e+f)
edges=((0,2,b,1),(0,3,c,-1),(1,2,d,-1),(1,3,e,1))
def born_poly(L,K,ss=(a,b,c,d,e,f)):
    a,b,c,d,e,f=ss
    x=(a+b+c,a+d+e,b+d+f,c+e+f)
    def h(b,c,d,e):
        # The two spectator denominators multiply the common numerator.
        return numerator(a,b,c,d,e,f)*(d+e+f)*(a+c+e)
    P=h(b,c,d,e)-h(d,e,b,c)-h(c,b,e,d)+h(e,d,c,b)
    P*=gfun(a,L)*gfun(f,L)
    for y in x:P*=gfun(1-y,K)
    return P/32
def kernels(J,ss=(a,b,c,d,e,f)):
    a,b,c,d,e,f=ss
    x=(a+b+c,a+d+e,b+d+f,c+e+f)
    edges=((0,2,b,1),(0,3,c,-1),(1,2,d,-1),(1,3,e,1))
    P=[0*a for _ in range(3)]
    H=F(0)
    for n in range(1,J+1):
        for i,j,s,sgn in edges:
            v=(1-s)**n
            P[0]+=2*H*sgn*v/n
            P[1]-=F(22*sgn,3*n)*v
            y=x[i]*x[j]
            w=sum(comb(n+m-1,m)*(1-y)**m for m in range(J-n+1))
            P[2]-=sgn*(H+F(1,n))*2*(y-s)**n*w/n
        H+=F(1,n)
    return P

def make(L,K,J,separate=False):
    if min(L,K,J)<1:raise ValueError('positive regulator orders required')
    P=born_poly(L,K)
    Q=kernels(J)
    if not separate:d={'sum':sum(Q)}
    else:d=dict(zip(('s2','ell','angular'),Q))
    result=dict(L=L,K=K,J=J,convention='Q=1, Born, stripped kappa, global soft map, Gs part of matched only, finite orders')
    rows=result['coefficients']={}
    t=time.time()
    for key,R in d.items():
        p=P*R
        print('project',L,K,J,key,len(p),flush=True)
        rows[key]=angles(p,4)
        print('done',[(k,len(t)) for k,t in rows[key].items()],round(time.time()-t,3),flush=True)
    return result
def value(data,z):
    guard=max(25,2*data["L"]+4*data["K"]+2*data["J"]+8)
    with mp.extradps(guard):
        c={k:{t:evaluate(read(v),z) for t,v in rows.items()} for k,rows in data['coefficients'].items()}
        if 'sum' not in c:c['sum']={t:mp.fsum(v[t] for v in c.values()) for t in ['same','cross']}
        for v in c.values():v['both']=v['same']+v['cross']
    return c
def path(L,K,J):return ROOT/'results'/('s4m3_%d_%d_%d.json'%(L,K,J))
def compute(L,K,J,separate=False):
    out=make(L,K,J,separate)
    mp.dps=39
    out['nine_z']={}
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        v=value(out,z)
        out['nine_z'][z]={k:{a:mp.nstr(b,35) for a,b in t.items()} for k,t in v.items()}
        if z=='0.5':print('midpoint',out['nine_z'][z],flush=True)
    path(L,K,J).write_text(json.dumps(out,separators=(',',':'))+'\n')
    return out
if __name__=='__main__':
    if len(sys.argv)>1:compute(*map(int,sys.argv[1:]))
    else:
        for n in range(1,4):compute(n,n,n,n<=2)
