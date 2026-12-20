"""Exact mixed residue reduction in Q(b,y,r)."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s_mix import *
from flint import fmpq_mpoly_ctx
from v20backr1s_mix1 import val
from v20backr1s_ib import canonical,om,shift,clean
from math import factorial
ctx=fmpq_mpoly_ctx.get(('b','y','r'))
one=ctx.constant(1);zero=ctx.constant(0);bg,yg,rg=ctx.gens()
class A:
    __slots__=('u','v')
    def __init__(self,u=0,v=one):
        if isinstance(u,A):self.u=u.u;self.v=u.v;return
        if not isinstance(u,type(one)):u=ctx.constant(u)
        if not u:self.u=zero;self.v=one;return
        if not v:raise ZeroDivisionError
        if not v.is_constant()and not u.is_constant():
            g=u.gcd(v)
            if not g.is_constant():u=u//g;v=v//g
        a=v.leading_coefficient()
        if a!=1:u=u*(1/a);v=v*(1/a)
        self.u=u;self.v=v
    def __bool__(self):return bool(self.u)
    def __repr__(self):return '('+str(self.u)+')/('+str(self.v)+')'
    def __hash__(self):return hash(str(self))
    def __lt__(self,x):return str(self)<str(x)
    def __eq__(self,x):
        if not isinstance(x,A):x=A(x)
        return self.u==x.u and self.v==x.v
    def __neg__(self):return A(-self.u,self.v)
    def __add__(self,x):
        if not isinstance(x,A):x=A(x)
        if not self:return x
        if not x:return self
        if self.v==x.v:return A(self.u+x.u,self.v)
        return A(self.u*x.v+self.v*x.u,self.v*x.v)
    __radd__=__add__
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return (-self)+x
    def __mul__(self,x):
        if not self or not x:return A()
        if not isinstance(x,A):x=A(x)
        return A(self.u*x.u,self.v*x.v)
    __rmul__=__mul__
    def __truediv__(self,x):
        if not isinstance(x,A):x=A(x)
        return A(self.u*x.v,self.v*x.u)
    def __rtruediv__(self,x):return A(x)/self
    def __pow__(self,n):return A(self.u**n,self.v**n)if n>=0 else A(self.v**(-n),self.u**(-n))
    def at(self,*x):
        return self.u(*x)/self.v(*x)

def addto(D,T,a=1):
    if a:
        for k,v in T.items():D[k]+=v*a
@cache
def matrix(S,H):
    n=len(S)+1
    G=[[A(t)for t in (*w,h)]for w,h in zip(S,H)]+[[A(t)for t in (*H,0)]]
    for i,g in enumerate(G):g.extend(A(int(i==j))for j in range(n))
    piv={};k=0
    for j in range(n):
        p=next((l for l in range(k,n)if G[l][j]),None)
        if p is None:continue
        piv[j]=k;G[k],G[p]=G[p],G[k]
        G[k]=[a/G[k][j]for a in G[k]]
        for l in range(n):
            if l!=k and G[l][j]:G[l]=[x-G[l][j]*y for x,y in zip(G[l],G[k])]
        k+=1
    if k==n:return 0,tuple(tuple(g[n:])for g in G)
    j=next(j for j in range(n)if j not in piv)
    a=tuple(-G[piv[k]][j]if k in piv else A(int(k==j))for k in range(n))
    return 1,a
def verify(b0=A(bg),y0=A(yg),r0=A(rg),mirror=False):
    @cache
    def calc(S,H,a,t):
        # nu=N-2-b-t
        n=len(S)
        if not n or not any(H)or not any(any(v)for v in S):return {}
        def pin(i,x=a):
            return calc(tuple(om(y,i)for j,y in enumerate(S)if i!=j),om(H,i),om(x,i),t)
        singular,J=matrix(S,H)
        nu=n-2-b0-t
        D=defaultdict(A)
        if singular:
            if J[-1]:
                for i,w in enumerate(J[:-1]):
                    if w:addto(D,calc(S,H,shift(a,i,-1),t+1)if a[i]else pin(i),
                              -w*(a[i]or 1)/J[-1])
                return clean(D)
            # Tangent to both H and F. Integrate an antiderivative on this fibre.
            if sum(bool(x)for x in J)==1:return {}
            i=next(j for j,q in enumerate(J)if q)
            e=shift(a,i);c=-1/(J[i]*e[i])
            for j,q in enumerate(J[:-1]):
                if q and i!=j:
                    addto(D,calc(S,H,shift(e,j,-1),t)if e[j]else pin(j,e),q*c*(e[j]or 1))
            return clean(D)
        if any(a):
            j=next(j for j,x in enumerate(a)if x)
            e=shift(a,j,-1)
            addto(D,calc(S,H,e,t),J[j][-1])
            for i,w in enumerate(J[j][:-1]):
                if w:addto(D,calc(S,H,shift(e,i,-1),t+1)if e[i]else pin(i,e),w*(e[i]or 1))
            return clean(D)
        if not J[-1][-1]or t>0:
            c=1/(n-1-2*nu)
            if J[-1][-1]:addto(D,calc(S,H,a,t-1),J[-1][-1]*c)
            for i,w in enumerate(J[-1][:-1]):
                if w:addto(D,calc(tuple(om(y,i)for j,y in enumerate(S)if i!=j),om(H,i),om(a,i),t-1),w*c)
            return clean(D)
        if t<0:
            c=1/J[-1][-1]
            addto(D,calc(S,H,a,t+1),(n+1-2*nu)*c)
            for i,w in enumerate(J[-1][:-1]):
                if w:addto(D,pin(i),-w*c)
            return clean(D)
        return {(*canonical(S,H),t):Q(1)}
    d=defaultdict(A)
    for i,q,c,f,M,v,dmax,Y in moments():
        if f!=1:continue
        for y in ((y0,1-y0)if mirror else (y0,)):
            D=1-y;P=1+r0
            values={'D':D,'y':y,'r':r0,'P':P,'1':1}
            n=len(M);L=n-2
            S=[[A(0)]*n for i0 in range(n)]
            for i0,j0 in combinations(range(n),2):
                s=M[i0]^M[j0]
                if s in val and val[s][0]+v[i0]+v[j0]==1:S[i0][j0]=S[j0][i0]=A(values[val[s][1]])
            S=tuple(map(tuple,S));H=tuple(1-a for a in v)
            rat=Q(1)
            for j0 in range(1,dmax+1):rat/=L-j0-b0
            raw=defaultdict(A)
            for nu,j,r,l,e,z,x in Y:
                raw[tuple(nu)]+=rat*y**l*D**e*r0**r*P**z*b0**j*Q(x)
            for a,w in raw.items():
                if not w:continue
                for k,t in calc(S,H,a,0).items():d[c,k]+=w*t
    print('cache',calc.cache_info())
    return clean(d)

def dump(T):
    rows=[]
    for (c,(S,H,t)),f in T.items():
        key=[(i,j,str(S[i][j].u))for i,j in combinations(range(len(S)),2)if S[i][j]]
        rows.append([c,H,key,str(f.u),str(f.v)])
        print(c,H,key,len(f.u),len(f.v),str(f.v.factor())[:180],flush=True)
    (results/'v20backr1s_ib.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    dump(verify())

