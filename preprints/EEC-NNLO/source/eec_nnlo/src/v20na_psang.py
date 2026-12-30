"""Exact two- and three-line angular reduction for the PS real contribution."""
from v20na_ps import *
from itertools import combinations
from collections import defaultdict
import time,gzip,json
class R:
    __slots__=('n','d')
    def __init__(self,n=0,d=1,simplify=True):
        if not n:self.n,self.d=o,one;return
        if isinstance(n,R):self.n,self.d=n.n,n.d;return
        if not isinstance(n,type(o)):n=o+n
        if not isinstance(d,type(o)):d=o+d
        if d==one:self.n,self.d=n,d;return
        assert d
        if simplify:
            g=n.gcd(d);n//=g;d//=g
        w=d.leading_coefficient()
        self.n,self.d=n/w,d/w
    def __bool__(self):return bool(self.n)
    def __add__(self,b):
        if not b:return self
        if not isinstance(b,R):b=R(b)
        if not self:return b
        if self.d==b.d:return R(self.n+b.n,self.d)
        h=self.d.gcd(b.d);p,q=self.d//h,b.d//h
        return R(q*self.n+p*b.n,self.d*q)
    __radd__=__add__
    def __neg__(self):return R(-self.n,self.d,False)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        if not isinstance(b,R):b=R(b)
        if not self or not b:return R()
        g=self.n.gcd(b.d);h=b.n.gcd(self.d)
        return R((self.n//g)*(b.n//h),(self.d//h)*(b.d//g),False)
    __rmul__=__mul__
    def __truediv__(self,b):
        b=R(b);return self*R(b.d,b.n,False)
    def __rtruediv__(self,b):return R(b)/self
    def __pow__(self,n):return R(self.n**n,self.d**n,False)

# 0=x (light), 1=y, 2=y+s, 3=B+s-y, 4=A+s+y, 5=A+s+x+y, 6=y+G (light), 7=G.
line=[x,y,y+s,B+s-y,A+s+y,A+s+x+y,y+G,G]
label=('x','y','U','V','W','T','c','g')
O=[R(p.subs({0:0,1:0,2:0})) for p in line]
mat=[[R(p.derivative(i))for i in range(3)]for p in line]
g0=[X/2,B/2,F/2]
m0=[[o,A*v/2,C*v/2],[A*v/2,s*v,o],[C*v/2,o,-s*v]]
E=[b+sum(w*t for w,t in zip(r,g0))for b,r in zip(O,mat)]
dot=[[sum(mat[i][k]*mat[j][l]*(g0[k]*g0[l]-m0[k][l]) for k in range(3)for l in range(3))
      for j in range(len(line))]for i in range(len(line))]
gram=[[E[i]*E[j]-dot[i][j]for j in range(len(line))]for i in range(len(line))]
def shift(P,key,alpha=R(1)):
    for k,v in key.items():
        if alpha and v:P[k]+=v*alpha
def det3(G):
    return sum((G[i][0]*(G[(i+1)%3][1]*G[(i+2)%3][2]-G[(i+1)%3][2]*G[(i+2)%3][1])for i in range(3)),R())
@lru_cache(None)
def scalar(ds):
    if not ds:return {'e':R(1)}
    q=Counter(ds);w=sorted(q)
    if len(w)==1:
        i=w[0]
        if len(ds)==1:return {}if i in (0,6)and not globals().get('regulated',False)else{label[i]:R(1)}
        assert len(ds)==2
        return {'e':1/gram[i][i]}
    if len(w)==2:
        return {''.join(label[i]for i in ds):R(1)}

    assert len(w)==3 and len(ds)<=4
    G=[[gram[i][j] for j in w] for i in w]
    Y=[E[i]for i in w]
    D=det3(G)
    def inv(v):
        return [det3([[r[j]if j!=k else x for j in range(3)] for r,x in zip(G,v)])/D for k in range(3)]
    T=inv(Y);out=defaultdict(R)
    if len(ds)==4:
        k=next(i for i,j in enumerate(w)if q[j]==2)
        H=sum(v*q for v,q in zip(T,Y))
        t=inv([(H-1 if j==k else R())+T[k]*Y[j]for j in range(3)])
        for i,v in zip(w,t):shift(out,scalar(tuple(j for j in w if j!=i)),v)
    for i,v in zip(w,T):
        if q[i]==1:shift(out,scalar(tuple(j for j in ds if j!=i)),v)
    return dict(out)
@lru_cache(None)
def moment(ds,ps):
    if not ps:return scalar(ds)
    q=Counter(ds);w=sorted(q)
    h=ps[0];P=defaultdict(R)
    if not w:
        if len(ps)==1:return {'e':E[h]}
        assert len(ps)==2
        return {'e':E[h]*E[ps[1]]+dot[h][ps[1]]/3}
    def dec(i):
        u=list(ds);u.remove(i)
        return tuple(u)
    if len(w)==1:
        i=w[0];D=dot[i][i]
        a=dot[i][h]/D
        shift(P,moment(ds,ps[1:]),E[h]-a*E[i])
        shift(P,moment(dec(i),ps[1:]),a)
        if len(ps)>=2:
            # conditional covariance of the two transverse components
            # for rank three: sum covariances of h with each other factor
            assert len(ps)<=3
            for j,k in enumerate(ps[1:]):
                rows=ps[1:j+1]+ps[j+2:]
                T=(dot[h][k]-a*dot[i][k])/2

                shift(P,moment(ds,rows),T*(1-E[i]**2/D))
                shift(P,moment(dec(i),rows),2*T*E[i]/D)
                shift(P,moment(dec(i),(i,)+rows),-T/D)
        return dict(P)
    assert len(w)==2 and len(ps)<=2
    i,j=w
    L,M,N=dot[i][i],dot[i][j],dot[j][j]
    D=L*N-M*M
    a=(dot[i][h]*N-dot[j][h]*M)/D
    b=(dot[j][h]*L-dot[i][h]*M)/D
    shift(P,moment(ds,ps[1:]),E[h]-a*E[i]-b*E[j])
    for n,t in [(i,a),(j,b)]:shift(P,moment(dec(n),ps[1:]),t)
    if len(ps)==2:
        k=ps[1];T=dot[h][k]-a*dot[i][k]-b*dot[j][k]
        shift(P,moment(ds,()),T)
        for l,m,R0 in [(i,i,N),(j,j,L),(i,j,-2*M)]:
            w=T*R0/D
            shift(P,moment(ds,()),-w*E[l]*E[m])
            shift(P,moment(dec(l),()),w*E[m])
            shift(P,moment(dec(m),()),w*E[l])
            shift(P,moment(dec(l),(m,)),-w)
    return dict(P)
def terms(M):
    data=defaultdict(dict)
    for q,v in M.terms():
        deg=tuple(map(int,q))
        p=tuple(k for k,m in zip([0,1,7],deg) for _ in range(m))
        data[p][(0,0,0)+deg[3:]]=v
    return [(p,T.from_dict(r))for p,r in data.items()]

@lru_cache(None)
def solve(mode):
    if mode:
        raise ValueError("Use v20na_psgen.gen() for terms with a secondary light line")
    st=time.time();out=defaultdict(R)
    for (a,j,l,n),(p,d)in parts().items():
        if a!=mode:continue
        ds=tuple(sorted(([0]if j==1 else [5]*(max(0,j-1)))+[l]*n+[6]*mode))
        for ps,q in terms(p):shift(out,moment(ds,ps),R(q,d))
        print(a,j,l,n,round(time.time()-st,2),max(len(t.n)for t in out.values()),flush=True)
    return {k:v for k,v in out.items()if v}
def archive(k):
    ans=solve(k)
    def dat(p):return [[*map(int,m[3:]),int(a.numerator),int(a.denominator)]for m,a in p.terms()]
    data={}
    for key,t in sorted(ans.items()):
        fac,ds=t.d.factor()
        print(key,len(t.n),len(t.d),fac,[(len(a),j)for a,j in ds],flush=True)
        data[key]=[dat(t.n/fac),[[dat(a),int(j)]for a,j in ds]]
    (base.ROOT/f'data/v20na_ps_{k}.json.gz').write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':
    import sys
    for j in sys.argv[1:]:archive(int(j))
