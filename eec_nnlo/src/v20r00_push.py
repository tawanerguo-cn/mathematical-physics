"""Sparse transverse polynomial recursion for nontrivial root systems."""
from v20r00_poly import *
from v20r00_pack import Ctx
from v20raypush import fkey

class Transverse(Project):
    def __init__(self,L,K):
        super().__init__(L,K)
        self.size=n=self.y.n
        self.field=C0=Ctx.get(tuple('v%d'%i for i in range(n))+('b',))
        self.z=C0.gens()[-1]
        self.bp=self.z**(K+1)
        self.shift=lru_cache(None)(self.shifter)
        self.factor=lru_cache(20000)(self.factor)
        self.rule={}
        for i,f in enumerate(self.y.keys):
            if len(f)==1:continue
            expr=C0.constant(0)
            for u,h in f:
                t=[0]*(n+1)
                for j,d in enumerate(u):
                    if d:t[self.y.lookup[fkey(ring().gens()[j])]]=d
                expr+=C0.from_dict({tuple(t):h})
            self.rule[i]=expr
    def shifter(self,i,m,l):
        z=self.z
        return {a:sum(q*z**int(w[-1])for w,q in p.terms())for a,p in Project.shift(self,i,m,l).items()}
    def factor(self,g):
        return self.field.term(1,g+(0,))
    def combine(self,B):
        if not B:return None
        if len(B)==1:return B[0]
        shift=tuple(map(min,zip(*(v for v,w in B))))
        p=sumfast(w if v==shift else w*self.factor(tuple(i-j for i,j in zip(v,shift)))for v,w in B)
        if not p:return None
        return shift,p
    def mix(self,T):
        R=self.R
        X=defaultdict(dict)
        mins=tuple(map(min,zip(*T)))
        start=[0]*self.y.n
        for i,k in R.hold:start[k]=mins[i]
        for d,Y in T.items():
            v=[0]*self.y.n
            for i,k in R.hold:v[k]=d[i]-mins[i]
            a=tuple(d[i]if i is not None else 0 for i in R.act)
            for t,row in enumerate(Y.tolist()):
                u=tuple(v)+(t,)
                for i,w in enumerate(row):
                    if w:X[a,i][u]=w
        W=defaultdict(lambda:defaultdict(list))
        for (a,i),B in X.items():
            q=self.field.from_dict(B)
            t=[0]*self.x.n
            for v,k in zip(a,R.act):
                if k is not None:t[k]=v
            for r,h,(c,y)in R.split(t):W[r,h][i].append((plus(tuple(start),y),q*c))
        return W
    def project(self,T):
        R=self.R
        tasks=self.mix(T)
        output=defaultdict(list)
        while tasks:
            i,n=max(tasks,key=lambda h:abs(h[1]+1))
            M=tasks.pop((i,n));V=defaultdict(list)
            for l,B in M.items():
                res=self.combine(B)
                if not res:continue
                r,u=res
                if n==-1:
                    for j,q in enumerate(R.E[i].tolist()[l]):
                        if q:output[j].append((r,u*q))
                else:
                    for j,q in self.shift(i,n,l).items():
                        v=u*q%self.bp
                        if v:V[j].append((r,v))
            if not V:continue
            ends,mons=self.block(i,n)
            for l,B in V.items():
                res=self.combine(B)
                if not res:continue
                r,u=res
                for (v0,k),P in ends.items():
                    if k>self.K:continue
                    for j,c in enumerate(P.tolist()[l]):
                        if c:output[j].append((plus(r,v0),(u*c*self.z**k)%self.bp))
                for (a,h,r0),P in mons.items():
                    for j,c in enumerate(P.tolist()[l]):
                        if c:tasks[a,h][j].append((plus(r,r0),u*c))
        ans={}
        for l,B in output.items():
            res=self.combine(B)
            if not res:continue
            p,u=res
            d=u.term_content().monomial(0)
            m=tuple(map(int,d[:-1]))
            if any(m):p=plus(m,p);u=u//self.factor(m)
            for i,f in sorted(self.rule.items(),key=lambda pair:len(pair[1])):
                if len(u)<80 or not u.degrees()[i]:continue
                if len(u)>15000 or len(f)>3 or len(f)==3 and u.degrees()[i]>2:continue
                g=list(self.field.gens());g[i]=f
                q=u.compose(*g)
                if len(q)<=len(u):u=q
            for e,v in u.terms():
                h=plus(p,tuple(map(int,e[:-1])))
                if h not in ans:ans[h]=Mat(self.K+1,self.R.outdim)
                ans[h][int(e[-1]),l]=v
        return ans
