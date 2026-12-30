"""Straight-line PS angular projection preserving Gram denominators."""
import v20na_psang as a
from v20na_psang import label,parts,terms
from flint import fmpq
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import os,subprocess,time,sys
ROOT=Path(__file__).resolve().parents[1];BUILD=ROOT/'build/v20na_ps'
class N:
    __slots__=('t','level')
    ops={}
    seq=[]
    def __new__(cls,t=0,level=0):
        if isinstance(t,N):return t
        obj=object.__new__(cls);obj.t=t;obj.level=level;return obj
    @staticmethod
    def put(q,r):
        if q in N.ops:return N.ops[q]
        n=N('z['+str(len(N.seq))+']',r)
        N.ops[q]=n;N.seq.append((n,q,r));return n
    def __bool__(self):return bool(self.t)
    def __neg__(self):
        return N(-self.t)if not isinstance(self.t,str)else N.put('-'+self.t,self.level)
    def __add__(self,x):
        b=N(x)
        if not self:return b
        if not b:return self
        if not isinstance(self.t,str)and not isinstance(b.t,str):return N(self.t+b.t)
        return N.put(str(self.t)+' + '+str(b.t),max(self.level,b.level))
    __radd__=__add__
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x

    def __mul__(self,x):
        b=N(x)
        if not self or not b:return N(0)
        if b.t==1:return self
        if self.t==1:return b
        if not isinstance(self.t,str)and not isinstance(b.t,str):return N(self.t*b.t)
        return N.put(str(self.t)+' * '+str(b.t),max(self.level,b.level))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=N(b)
        if not self or b.t==1:return self
        return N.put('T('+str(self.t)+') / ('+str(b.t)+')',max(self.level,b.level))
    def __rtruediv__(self,b):return N(b)/self
    def __pow__(self,n):
        if not n:return N(1)
        return self*(self**(n-1))
V=[N(n,int(n in 'CF'))for n in 'XABsvCF']
def poly(P):
    def rec(p):
        if len(p)==1:
            m,c=next(iter(p.items()))
            z=N(1)
            for t,n in zip(V,m):
                if n:z*=t**n
            return N(int(c.numerator))*z/int(c.denominator)
        h,g={},{}
        i=max(range(7),key=lambda i:10000*int(i>=5 and any(r[i]for r in p))+sum(r[i]>0 for r in p))
        for m,w in p.items():
            if m[i]:
                r=list(m);r[i]-=1;h[tuple(r)]=w
            else:g[m]=w
        return V[i]*rec(h)+(rec(g)if g else 0)
    return rec({tuple(map(int,m[3:])):c for m,c in P.terms()})if P else N(0)
def expr(P):return poly(P.n)/poly(P.d)
def label_num(name):return [label.index(q)for q in name]

def gen():
    N.ops.clear();N.seq.clear()
    E=list(map(expr,a.E))
    G=[[expr(t)for t in row]for row in a.gram]
    D=[[expr(t)for t in row]for row in a.dot]
    old=(a.R,a.E,a.gram,a.dot)
    a.moment.cache_clear();a.scalar.cache_clear()
    a.R,a.E,a.gram,a.dot=N,E,G,D
    try:
        vals=[defaultdict(N),defaultdict(N)]
        for (k,j,l,n),(p,d)in parts().items():
            ds=tuple(sorted(([0]if j==1 else [5]*(max(0,j-1)))+[l]*n+[6]*k))
            P=defaultdict(N)
            for ps,Q in terms(p):
                a.shift(P,a.moment(ds,ps),poly(Q))
            den=poly(d)
            a.shift(vals[k],P,1/den)
        out=[]
        for row in vals:
            ans=N()
            for key,f in row.items():
                if key=='e':W=N(1)
                else:
                    ids=label_num(key)
                    def call(n,*params):
                        return N.put(n+'('+','.join(str(t.t)for t in params)+')',max(t.level for t in params))
                    if len(ids)==1:
                        i=ids[0]
                        W=call('single',E[i],G[i][i])
                    else:
                        i,j=sorted(set(ids))
                        if i==6 or j==6:i,j=6,i if j==6 else j
                        if i in (0,6) and j in (0,6):
                            W=call('nullpair',E[i],E[j],G[i][j])
                        elif i in (0,6):
                            W=call('light'+str(len(ids)-1),E[i],E[j],G[i][j],G[j][j])
                        else:
                            if ids.count(j)>ids.count(i):i,j=j,i
                            W=call('heavy'+str(len(ids)-1),E[i],E[j],G[i][j],G[i][i],G[j][j])
                ans+=f*W
            out.append(ans)

        body=[[],[]]
        for v,q,r in N.seq:body[r].append(v.t+'='+q+';')
        print('scalar counts',len(body[0]),len(body[1]),flush=True)
        return len(N.seq),body,[q.t for q in out]
    finally:
        a.R,a.E,a.gram,a.dot=old
        a.moment.cache_clear();a.scalar.cache_clear()
def build(quad=False):
    BUILD.mkdir(exist_ok=True,parents=True)
    n,(p,q),out=gen()
    src=(ROOT/'src/v20na_ps.cpp').read_text(encoding='utf8')
    dest=BUILD/('quad.cpp'if quad else 'ext.cpp')
    src=src.replace('/*N*/',str(n)).replace('/*P*/','\n'.join(p)).replace('/*Q*/','\n'.join(q))
    src=src.replace('/*E*/','return takepoly?'+out[0]+'+'+out[1]+':'+out[1]+';')
    dest.write_text(src,encoding='utf8')
    subprocess.run(['g++','-std=gnu++17','-O1','-fno-math-errno','-fno-trapping-math','-march=native',
                    '-shared',str(dest),'-o',str(dest.with_suffix('.dll'if os.name=='nt'else '.so')),'-lquadmath']
                    +(['-DQUAD']if quad else [])+([]if os.name=='nt'else ['-fPIC']),check=True)
if __name__=='__main__':build('--quad'in sys.argv)
