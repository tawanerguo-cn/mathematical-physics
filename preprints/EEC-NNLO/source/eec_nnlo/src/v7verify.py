"""Independent checks by shifted Gaussian tensor traces, free phase, and differential transport."""
from v7rvreduce import rows,hermite,check
from v7loop import param,files,load,unpack
from v7energy import *
from math import comb,factorial
def wick(F,m,t,e):
    alpha=param(m);dim=4-2*e
    s=[F.s[p](t)/F.H(t) for p in F.edges]
    g=[[Q(0) for j in range(5)] for i in range(5)]
    for (i,j),u in zip(F.edges,s):g[i+1][j+1]=g[j+1][i+1]=u
    T=[sum(y for p,y in zip(m,alpha) if p>>j&1) for j in range(4)]
    for i in range(1,5):g[0][i]=g[i][0]=-dot(T,g[i][1:])
    T2=g[0][0]=-dot(T,g[0][1:])/2
    g[0][0]*=2
    shifts=[T2]+g[0][1:]
    delta=sum(x*F.mass(mask)(t) if mask.bit_count()>1 else 0 for x,mask in zip(alpha,m))/F.H(t)-T2
    assert delta>0
    @lru_cache(None)
    def contract(ls):
        if not ls:return Q(1)
        return sum(g[ls[0]][b]*contract(ls[1:i]+ls[i+1:]) for i,b in enumerate(ls[1:],1))
    @lru_cache(None)
    def tensor(u):
        # expand (l-T)^2 and 2p.(l-T); radial powers l^2 are traced first
        from itertools import product
        val=Q(0)
        for k in range(u[0]+1):
            b=(u[0]-k,*u[1:])
            for counts in product(*(range(a+1) for a in b)):
                if sum(counts)%2:continue
                l=sum(counts)//2
                ls=tuple(i for i,d in enumerate(counts) for _ in range(d))
                r=len(m)-2-k-l
                assert r>=-1
                f=contract(ls)*comb(u[0],k)*prod(comb(a,j)*x**(a-j) for a,j,x in zip(b,counts,shifts))
                f*=prod(dim/2+l+j for j in range(k))
                f*=prod(e+i for i in range(-1,r))
                val+=f*delta**(-r)
        return val
    @lru_cache(None)
    def fac(d,X,u):
        return dim**d*prod(x**a for x,a in zip(s,X))*tensor(u)
    return fac
def rv_point(src,pair='02',t=Q(11,19),e=Q(-7,5)):
    obj=load(files[src]);scale=Q(*obj.get('multiplier',[1,1]))
    F=Fibre(tuple(map(int,pair)),*sample(4));sectors={};yp=defaultdict(Q)
    for c,ext,ms,ts in obj['rows']:
        if ms[-1].bit_count()<2:continue
        m=tuple(ms)
        if m not in sectors:sectors[m]=wick(F,m,t,e)
        w=sectors[m]
        v0=sum(q*w(d,X,u) for q,d,X,u in map(unpack,ts))
        yp[m,c]+=scale*v0/prod(F.masslist[x](t)/F.H(t) for x in ext)
    count=0
    for p,m,c,F,phi,y in rows(src):
        if p==pair:
            assert yp.pop((m,c))*U(t)**2/F.H(t)**3==value(y,t,e)
            count+=1
    assert not any(yp.values())
    print(src,'Wick',count,flush=True)
    return count
def free():
    from cdr_phase import Projection,F as q
    checks=[]
    for n in (4,5):
        for e in (Q(0),Q(-1,3)):
            h=1-real(e);z=mp.mpf('0.73')
            pr=Projection(q(4-2*e),n)
            ref=pr.value({(0,0,0):Q(1)},z)
            b=mp.beta(2*h+1,2*h+1)*mp.beta(2*h,h)**(n-4)*(z*(1-z))**(h-1)/mp.beta(h,h)/2
            test=b*mp.quad(lambda t:t**((n-3)*h-1)*(1-t)**(1+4*h)*mp.hyp2f1(2*h+1,2*h+1,4*h+2,z*(1-t)),[0,1])
            err=abs(ref-test)/ref;assert err<mp.mpf('1e-38')
            checks.append([n,str(e),mp.nstr(err,5)])
    return checks
def pff(y,e):
    a=aggregate(y,e);L=one
    for f,j in a:
        if j:L=L*P(list(f))**j//L.gcd(P(list(f))**j)
    return sum(b*(L//P(list(f))**j if j else L) for (f,j),b in a.items()),L
def rvquad(src):
    # one real or complex quadratic, and if present an endpoint Phi
    want={'complex','endpoint','regular'}
    out={}
    for p,m,c,F,phi,y in rows(src):
        case='endpoint' if not phi(0)*phi(1) else 'complex' if phi.degree()==2 and phi.discriminant()<0 else 'regular'
        if case not in want:continue
        want.remove(case)
        d,a,t=hermite(y,F.H,phi);check(y,F.H,d,a,t,phi)
        e=Q(-2,5);num,den=pff(y,e)
        W=lambda t:(mpval(F.H,t)**3/mpval(phi,t)/(t*(1-t))**2)**real(e)
        direct=mp.quad(lambda t:W(t)*mpval(num,t)/mpval(den,t),[0,1])
        val=mp.fsum(mp.quad(lambda t: W(t)*mpval(b,t)/(mpval(P(list(f)),t) if j else 1),[0,.5,1]) for (f,j),b in aggregate(a,e).items())/real(d(e))
        err=abs(direct-val)/(1+abs(direct));assert err<mp.mpf('1e-37'),err
        out[case]=dict(pair=p,mask=m,color=c,vint=mp.nstr(val,38),scaled_error=mp.nstr(err,4))
        if not want:break
    return out
def kz():
    # log differential of all periods, including endpoints and a complex-conjugate pair
    e=-mp.mpf('0.75');i=mp.j
    x=mp.mpf('0.2')
    a=[0,1,-2-x,-x+2*i,-x-2*i,3+x,5-x]
    speed=[0,0,-1,-1,-1,1,-1];w=[-2,-2,3,-1,-1,0,0]
    def W(t):return (t**2*(1-t)**2*((t+x)**2+4)/(t+2+x)**3)**(-e)
    J=[mp.quad(lambda t:W(t)/(t-r),[0,1]) for r in a]
    errs=[abs(dot(w,J))]
    for k,r in enumerate(a):
        der=mp.quad(lambda t:W(t)/(t-r)*(speed[k]/(t-r)-e*mp.fsum(u*s/(t-b) for b,u,s in zip(a,w,speed))),[0,1])
        rhs=e*mp.fsum(u*(J[k]-J[j])*(speed[k]-s)/(r-b) for j,(b,u,s) in enumerate(zip(a,w,speed)) if j!=k)
        errs.append(abs(der-rhs))
    assert max(errs)<mp.mpf('1e-38')
    return mp.nstr(max(errs),5)
if __name__=='__main__':
    mp.dps=49
    o={'free_phase':free(),'KZ':kz()}
    for s in ('RVs','RVq','RVg'):
        o[s]={'quad':rvquad(s),'Wick_exact':rv_point(s)}
    (root/'results/v7energy_verify.json').write_text(json.dumps(o,indent=1)+'\n')
