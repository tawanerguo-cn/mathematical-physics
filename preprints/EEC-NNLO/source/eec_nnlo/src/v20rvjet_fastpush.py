"""Polynomial numerators over factored external denominators for the Euler pushes."""
from v20rvjet_euler import *
from collections import defaultdict
B0=(0,)*len(names)
bvar=pool.gens()[-1]
bcap=bvar**NQ
def to_poly(v):
    return pool.from_dict({B0+(i,):c for i,c in enumerate(v.coeffs()) if c})
def mult(p,v):
    for i,k in p:
        if k:v=v*mon(i,k)
    return v
def rational(L):
    if not L:return (),pool.constant(0)
    if len(L)==1:return L[0]
    lo=defaultdict(int)
    for p,v in L:
        for i,k in p:lo[i]=min(lo[i],k)
    cm=tuple((i,-k)for i,k in sorted(lo.items())if k)
    W=[]
    for p,v in L:
        u=mult(monadd(p,cm),v)
        if not u:continue
        W.append(u)
        while len(W)>=2 and len(W[-2])<=2*len(W[-1]):
            y=W.pop();W[-1]+=y
    A=sum(W,pool.constant(0))
    if not A:return (),A
    for i,n in cm:
        for _ in range(n):
            g,r=divmod(A,mon(i,1))
            if r:break
            A=g;lo[i]+=1
    return tuple(sorted((i,k)for i,k in lo.items()if k)),A
def decode(R):
    T={}
    for k,(p,A)in R.items():
        W=defaultdict(lambda:[Q(0)]*NQ)
        for e,v in A.terms():W[tuple(map(int,e[:-1]))][e[-1]]=v
        for v,c0 in W.items():
            u=tuple((ident(x),n)for x,n in zip(C.gens(),v)if n)
            T[monadd(p,u),k]=Series(c0,prec=NQ)
    return T
class FastEuler(Euler):
    def mix(self,T):
        W=defaultdict(dict)
        for (p,k),v in T.items():
            if not v.length():continue
            ex=[0]*len(names);p1=[];p2=[]
            for i,n in p:
                if degrees[i][self.E.var]:p1.append((i,n))
                elif n>0 and len(P[i])==1:
                    for j,m in enumerate(degrees[i]):ex[j]+=n*m
                else:p2.append((i,n))
            G=W[tuple(p1),k,tuple(p2)]
            for j,c in enumerate(v.coeffs()):
                if c:G[tuple(ex)+(j,)]=c
        return [(p,k,m,pool.from_dict(u))for (p,k,m),u in W.items()]
    def run(self,T,check=True):
        start=time.time();E=self.E
        make=lambda:defaultdict(list)
        work=defaultdict(make)
        S=self.mix(T)
        print('mixed',len(S),flush=True)
        for p,k,ext,v in S:
            for (i,n,m),g in self.decompose(p).items():
                work[i,n][k].append((monadd(ext,m),v*g))
        print('partial',sum(sum(map(len,t.values()))for t in work.values()),round(time.time()-start,2),flush=True)
        out=make();bad=make()
        def simple(i,k,p,v):
            D=E.bound if i<0 else E.Y[i]
            for q in range(D.ncols()):
                if D[k,q]:out[q].append((p,v*D[k,q]))
            if i>=0 and i!=E.pivot:
                C0=E.J[i]*E.B[i]-eye(self.n)
                for q in range(C0.ncols()):
                    if C0[k,q]:bad[i,q].append((p,v*C0[k,q]))
        while work:
            i,n=max(work,key=lambda h:abs(h[1]+1))
            W=work.pop((i,n))
            for k,L in W.items():
                p,v=rational(L)
                if not v:continue
                if n==-1:
                    simple(i,k,p,v)
                    continue
                for j,a,u in self.coeff(i,n)[k]:
                    f=(v*to_poly(u))%bcap
                    if not f:continue
                    if j==-1:
                        r,s,z,lc=E.coef[i];L0=s+r*E.endpoint
                        if L0:
                            c,m=factor(L0)
                            simple(-1,a,monadd(p,monscale(monadd(m,monscale(lc,-1)),n+1)),f*(c/z)**(n+1))
                        elif n<0:
                            for (m,slot),v0 in self.edge(i,-n-1,a).items():
                                simple(-1,slot,monadd(p,m),(f*to_poly(v0))%bcap)
                        continue
                    t=[0]*len(self.M);t[i]=n+1;t[j]=-1
                    for (h,m,r),g in self.partial(tuple(t)).items():
                        if h==i and m==n:continue
                        work[h,m][a].append((monadd(p,r),f*g))
            print('bucket',i,n,len(W),round(time.time()-start,1),flush=True)
        self.miss={k:V for k,L in bad.items()if (V:=rational(L))[1]}
        if check and self.miss:raise ValueError(('inactive rows',[(str(E.poles[i]),k)for i,k in self.miss]))
        return decode({k:rational(L)for k,L in out.items()})

