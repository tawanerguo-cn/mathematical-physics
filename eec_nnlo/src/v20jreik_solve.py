"""Euler reduction and exact alternating sums for the Lambda_11 and Lambda_15 sectors."""
from v20jreik import *
from v20jpent_final import PentaEuler
from v20rvjet_astage import grouped
from v20rvjet_apush import delta
from v20rvjet_aweight import cv
from v20rvjet_period import mat,moments
from v20hard import _private
import json
import sys

@lru_cache(None)
def period6():
    from v20kq import periods
    return periods(6)

def connection11(j):
    _,G=connection(j)
    E=[kron(g[:7,:7],s.eye(2)) for g in G]
    for k in range(3):
        E[k]+=s.eye(14)*(1+3*int(j!=2-k))
    # dY/b = (1+Y)dlog(u) - Y dlog(1-u).
    return (E[1]+E[2]+E[3],E[0],
            E[1]+kron(s.eye(7),s.Matrix([[0,0],[1,1]])),
            E[2]-kron(s.eye(7),s.diag(0,1)),E[4],E[5])

class Energy(PentaEuler):
    def __init__(self,j,top):
        self.top=top
        if top==15:
            super().__init__(j)
            return
        assert top==11
        self.j=j
        E=connection11(j)
        root=E[2:];d=14
        F=[s.diag(*(4*[v]))for v in (E[0]+E[4]+E[5],E[1],s.zeros(d))]
        for i in range(4):
            for l in range(4):
                if i==l:continue
                for k,coeff in enumerate(delta(1,i,l)[1]):
                    if coeff:
                        F[k][i*d:(i+1)*d,i*d:(i+1)*d]+=coeff*root[l]
                        F[k][i*d:(i+1)*d,l*d:(l+1)*d]-=coeff*root[l]
        self.Z,self.T=root,F
        self.M=[None,tuple(map(mat,root)),tuple(map(mat,F))]

    def boundary(self):
        if self.top==15:return super().boundary()
        H=regular_gamma((1,-1),())
        A=angular0(self.j)
        v=[]
        for n in range(N+1):
            p=kron(A[n][:7,:],s.Matrix([1,0]))
            for i in range(1,n+1):
                p+=kron(A[n-i][:7,:],s.Matrix([0,H[i]]))
            v.append(p)
        K=moments(self.Z[0],self.Z[1],v)
        return [u.col_join(s.zeros(u.rows,1))for u in K]

    def periods(self,cap):
        assert cap<=6,cap
        engine=_private('v20rvjet_afinal')
        engine.alternating5=period6
        engine.boundary=lambda j:(self,self.boundary())
        return engine.high(self.j,cap)

    def reduce_table(self,raw):
        R0={(pw,i,(key,g)):cv(v) for key,t in raw.items()for (pw,i,g),v in t.items() if v}
        for stage in (1,2):
            R0=grouped(stage,self,R0,False)
        self.clear()
        out=defaultdict(dict)
        for (pw,i,(key,g)),v in R0.items():
            if v.length():out[key][i,g]=v
        return out

def combine_row(terms,K):
    ans=defaultdict(lambda:s.S.Zero)
    cache={}
    for (i,g),v in terms.items():
        for n,r in enumerate(v.coeffs()):
            if not r or n>6:continue
            assert n>=7-len(K),(n,len(K))
            for h in range(7-n):
                key=g,i,h
                if key not in cache:
                    cache[key]=sum(reg(g)[l]*K[h-l][i]for l in range(h+1))
                ans[n+h-5]+=s.Rational(str(r))*cache[key]
    return {k:s.expand(v)for k,v in ans.items()}

def solve(j,top,tables):
    start=time.time()
    E=Energy(j,top)
    terms=E.reduce_table(tables)
    cap=6-min(v.valuation()for t in terms.values()for v in t.values())
    print('reduced',j,top,'cap',cap,'groups',len(terms),'seconds',round(time.time()-start,2),flush=True)
    K=E.periods(cap)
    result={k:combine_row(w,K) for k,w in terms.items()}
    print('finished',j,top,'seconds',round(time.time()-start,2),flush=True)
    return result

if __name__=='__main__':
    for j in [0,1,2]:
        tabs=rawtables(j,('FAf',))[11]
        A=solve(j,11,tabs)
        print(j,{c:{k:float(v.evalf())for k,v in z.items()}for c,z in A.items()},flush=True)
        if j==0:T=A
        else:T={c:merge(T[c],A[c])for c in T}
    print('FAf',T,flush=True)
