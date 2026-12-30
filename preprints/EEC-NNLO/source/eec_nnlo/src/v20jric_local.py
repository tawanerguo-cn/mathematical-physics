"""Taylor expansion of rational functions in one variable with factored outer coefficients."""
from v20jric_fast import *
from v20rvjet_fastpush import to_poly,bcap
from v20rvjet_push import factor,monadd,monscale,extend,stack
from math import comb
from collections import Counter
def choose(n,k):
    if n>=0:return comb(n,k)
    return (-1)**k*comb(k-n-1,k)
def rat(L,aux):
    L=[(p,V)for p,V in L if V]
    if not L:return (),pool.constant(0)
    lo=defaultdict(int)
    for p,v in L:
        for i,k in p:lo[i]=min(lo[i],k)
    cm=tuple((i,-k)for i,k in sorted(lo.items())if k)
    atom0=atom if aux else mon
    def den(p):return sum(rep(i)[1]*k for i,k in p)if aux else 0
    m=max(den(monadd(p,cm))for p,v in L)
    D=pool.constant(0)
    for p,v in L:
        g=monadd(p,cm);d=m-den(g)
        if d:v=v*atom(-1,d)
        for i,n in g:v=v*atom0(i,n)
        D+=v
    if not D:return (),D
    for i,n in cm:
        for _ in range(n):
            a0,z=divmod(D,atom0(i,1))
            if z:break
            D=a0;lo[i]+=1
            if aux:m-=rep(i)[1]
    while m>0:
        v,z=divmod(D,atom(-1,1))
        if z:break
        m-=1;D=v
    if m:lo[ident(h)]-=m
    return tuple((i,k)for i,k in sorted(lo.items())if k),D
def unpack(R,aux):
    gens=[ident(q)for q in (X,Y,1+a,d,1+h,1+a+h*c,l)]if aux else [ident(q)for q in C.gens()]
    T={}
    for k,(p,D)in R.items():
        Z=defaultdict(lambda:[Q(0)]*NQ)
        for m,v in D.terms():Z[tuple(map(int,m[:-1]))][int(m[-1])]=v
        for m,vals in Z.items():
            k0=monadd(p,tuple((i,n)for i,n in zip(gens,m)if n))
            addterm(T,(k0,k),Series(vals,prec=NQ))
    return T

def mixY(T,e):
    # Here all X projections carry just one denominator per component.
    W=defaultdict(list)
    for (p,k),v in T.items():
        if v.length():W[k].append((p,v))
    gens=[ident(x)for x in (X,Y,1+a,d,1+h,1+a+h*c,l)]
    for k,S0 in W.items():
        lo=defaultdict(int)
        for p,v in S0:
            for i,n in p:lo[i]=min(lo[i],n)
        cm=tuple((i,-n)for i,n in sorted(lo.items())if n)
        m=defaultdict(dict)
        for p,v in S0:
            ex=[0]*len(names)
            for i,n in monadd(p,cm):ex[gens.index(i)]+=n
            j=ex[e.var];ex[e.var]=0
            W0=m[j];t=tuple(ex)
            for r,v0 in enumerate(v.coeffs()):
                if v0:W0[t+(r,)]=v0
        ext=();q=[0]*len(e.M);z=Q(1)
        for i,n0 in cm:
            n=-n0
            if degrees[i][e.var]:
                p=e.ids.index(i)
                q[p]+=n
                w,y=e.coef[p][2:]
                z*=w**n
                ext=monadd(ext,monscale(y,n))
            else:ext=monadd(ext,((i,n),))
        yield k,q,ext,{j:pool.from_dict(v)*z for j,v in m.items()}
class Taylor(Euler):
    def terms(self,q,ext,Z,i):
        E=self.E
        deg=max(Z)
        zero=pool.constant(0)
        hi=-q[i]-1 if i>=0 else deg+sum(q)
        if hi<0:return []
        rest=ext;mul=Q(1);powers=[]
        for j,n in enumerate(q):
            if not n or i==j or (i<0 and not j):continue
            u,V=E.diff(max(i,0),j)
            if i>=0:
                rest=monadd(rest,monscale(V,n));mul*=u**n
                powers.append((n,1/u,monscale(V,-1)))
            else:powers.append((n,u,V))
        if i<=0:
            coeff=[rat([(rest,Z.get(r if i==0 else deg-r,zero)*mul)],True)for r in range(hi+1)]

        else:
            u,V=E.diff(i,0)
            coeff=[]
            for r in range(hi+1):
                T=[(monadd(rest,monscale(V,m-r)),v*(choose(m,r)*mul*u**(m-r)))for m,v in Z.items()if m>=r]
                coeff.append(rat(T,True))
        for n,u,V in powers:
            target=[]
            for r in range(hi+1):
                T=[(monadd(p,monscale(V,s0)),v*(choose(n,s0)*u**s0))for s0,(p,v)in enumerate(reversed(coeff[:r+1]))if v]
                target.append(rat(T,True))
            coeff=target
        return [(q[i]+r if i>=0 else hi-r,z)for r,z in enumerate(coeff)if z[1]]
    def local(self,T):
        E=self.E;t=time.time()
        work=defaultdict(lambda:defaultdict(list))
        for k,q,ext,Z in mixY(T,E):
            print('init',k,q,max(Z),round(time.time()-t,2),flush=True)
            for i in range(-1,len(q)):
                L=self.terms(q,ext,Z,i)
                for n,z in L:work[max(i,0),n][k].append(z)
                if L:print('powers',i,'largest',max(len(V)for n,(p,V)in L),round(time.time()-t,2),flush=True)
        return work
    def run(self,T):
        E=self.E;t=time.time();work=self.local(T)
        out=defaultdict(list);bad=defaultdict(list)
        while work:
            i,n=max(work,key=lambda w:abs(w[1]+1))
            W=work.pop((i,n))
            for k,L in W.items():
                p,v=rat(L,True)
                if not v:continue
                if n==-1:
                    D=E.Y[i]
                    for g in range(D.ncols()):
                        if D[k,g]:out[g].append((p,v*D[k,g]))
                    if i!=E.pivot:
                        R0=E.J[i]*E.B[i]-eye(self.n)
                        for g in range(self.n):
                            if R0[k,g]:bad[i,g].append((p,v*R0[k,g]))
                    continue

                for j,g,v0 in self.coeff(i,n)[k]:
                    assert j>=0
                    f=(v*to_poly(v0))%bcap
                    if not f:continue
                    q=[0]*len(self.M);q[i]=n+1;q[j]=-1
                    for (l0,h0,r),z in self.partial(tuple(q)).items():
                        if (l0,h0)==(i,n):continue
                        work[l0,h0][g].append((monadd(p,r),f*z))
            print('bucket',i,n,len(W),round(time.time()-t,2),flush=True)
        trouble=[(i,k)for (i,k),L in bad.items()if rat(L,True)[1]]
        assert not trouble,[(str(E.poles[i]),k)for i,k in trouble]
        return unpack({k:rat(L,True)for k,L in out.items()},True)
def run():
    G,S0=initialX()
    U,V,J,E=G
    T=readstage(U);print('X inputs',shape(T),flush=True)
    op=Taylor(V)
    W=op.run(T)
    print('Y',shape(W),flush=True);stash(V,W)
if __name__=='__main__':run()
