"""Toric residues of the original scalar loop projection at b=-epsilon."""
from v20jric_audit4_sum import *
from flint import fmpz_mat
from math import prod
import sympy as sy

def pieces(T,N,order):
    lo,wl,out=combine(T,N,order)
    P,B,V,M,y,slope=chart(N,order)
    w0=V@lo[:-1]+M@wl
    forms=[]
    for g in P:
        D=list(g.terms())
        ex=np.array([list(map(int,e[:-1])) for e,v in D])
        val=ex@V.T;val-=val.min(0)
        forms.append((val,[v for e,v in D]))
    for b,G in out.items():
        D=list(G.terms())
        terms=np.array([list(map(int,e))for e,v in D]);t=terms[:,-1]
        vals=terms[:,:-1]@V.T+w0+(t[:,None]+1)//2*V[:,2][None,:]
        for k,(i,j) in enumerate(pairs):
            L=vals+(B[i]+B[j])@V.T;J=L<=0
            slopes=slope-3*V[:,2]*int(order[1]not in (i,j))
            for q in y:
                n=J[:,q].sum(1)+1-b
                for u in np.flatnonzero(n>=4):
                    f=q[L[u,q]<=0];z=q[L[u,q]>0]
                    assert n[u]==4 and not any(L[u,f]) and V[f,2].sum()>0
                    assert t[u]==0,('angular derivative',t[u],N,k)
                    g=Q(abs(fmpz_mat(V[q].tolist()).det()),prod(map(int,slopes[f]))*2)
                    a=tuple(map(int,L[u,z]-1))
                    rest=[]
                    for (val,coefs),pow0 in zip(forms,wl):
                        if not pow0:continue
                        mon=defaultdict(Q)
                        for w in np.flatnonzero((val[:,f]==0).all(1)):
                            mon[tuple(map(int,val[w,z]))]+=coefs[w]
                        if len(mon)==1:
                            assert next(iter(mon))==(0,)*len(z)
                            g*=next(iter(mon.values()))**int(pow0)
                        else:rest.append((tuple(sorted(mon.items())),int(pow0)))
                    yield b,k,a,tuple(sorted(rest)),g*D[u][1]
def collect(c):
    D=rows(c);W=defaultdict(Q);events=Counter()
    for N,T in D.items():
        for j,O in enumerate(perm):
            for b,k,a,L,v in pieces(T,N,O):
                W[N,j,b,k,a,L]+=v;events[N]+=1
    W={k:v for k,v in W.items()if v}
    print(c,'pieces',sum(events.values()),len(W),events,flush=True)
    return W

@lru_cache(None)
def integrate(a,L):
    x,y=sy.symbols('x y')
    vars=(x,y)[:len(a)]
    f=prod(t**k for t,k in zip(vars,a))
    for poly,n in L:
        f*=sum(sy.Rational(str(h))*prod(t**k for t,k in zip(vars,ex))for ex,h in poly)**n
    if len(a)==2:
        u,v=next((u,v)for u,v in [(x,y),(y,x)]if sy.degree(sy.denom(f),v)<=2)
        if sy.degree(sy.numer(f),v)>0:print('mixed',a,f,flush=True)
        assert sy.degree(sy.numer(f),v)<=0
        g=sy.denom(f)
        f=sy.cancel(sy.numer(f)/sy.sqrt(g.subs(v,0)*g.subs(v,1)))
        f=sy.powdenest(sy.factor(f),force=True)
    elif not a:return f
    else:u=x
    out=0
    for t in sy.Add.make_args(sy.apart(f,u)):
        n,g=sy.fraction(t)
        if not g.has(u):
            out+=sum(p/g/(k+1)for (k,),p in sy.Poly(n,u).terms());continue
        h,row=sy.factor_list(g,u)
        (p,k),=row
        assert sy.degree(p,u)==1 and not n.has(u)
        d=p.subs(u,0);e=p.subs(u,1)
        out+=n/h/(e-d)*(sy.log(e/d)if k==1 else (e**(1-k)-d**(1-k))/(1-k))
    return sy.expand_log(out,force=True).expand()
def evaluate(c):
    T=collect(c);s=defaultdict(lambda:sy.S.Zero)
    for (N,j,b,k,a,L),v in T.items():s[N]+=sy.Rational(str(v))*integrate(a,L)
    t=sy.expand(sum(s.values()))
    print('totals',dict(s),t,16*t,flush=True)
    return s
if __name__=='__main__':evaluate(sys.argv[1] if len(sys.argv)>1 else 'FFF')
