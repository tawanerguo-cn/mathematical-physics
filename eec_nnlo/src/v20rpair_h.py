"""Move h=∞ to u=1, before the hard half-line Euler integration."""
from v20rpair_euler import *
from v20rvjet_euler import factor,degrees,names,addterm,monscale
from v20rvjet_fastpush import FastEuler
J=1+a+V
@lru_cache(None)
def maps(i):
    p=P[i]
    if not degrees[i][names.index('h')]:return ((i,1),),(),0
    assert p.derivative('h')==1
    q=p-h
    if not q:return factor(J)[1],factor(h)[1],1
    if q==J:return factor(J)[1],(),1
    return (),factor(q+(J-q)*h)[1],1
class Compact(FastEuler):
    def __init__(self,E):
        n=E.n
        W=Push([(h,eye(n)),(h-1,6*eye(n))],'h',extra=[
            (p+(J-p)*h,None)for p in pieces[1:7]])
        e=E.Y[E.poles.index(h+J)]
        for j,p in enumerate(W.poles):
            if p==h:W.Y[j]=E.Y[E.poles.index(h)]-e
            elif p==h-1:W.Y[j]=-e
            else:
                q=p.subs({'h':0})
                W.Y[j]=E.Y[E.poles.index(h+q)]-e
        super().__init__(W)
    def run(self,T,check=True):
        W={}
        for (p,k),v in T.items():
            up=factor(J)[1];e=2
            for i,u in p:
                L,Y0,g=maps(i)
                up=monadd(up,monscale(L,u),monscale(Y0,u));e+=u*g
            up=monadd(up,monscale(factor(h-1)[1],-e))
            addterm(W,(up,k),-v if e%2 else v)
        return super().run(W,check)

from v20rvjet_fastpush import pool
class Mixed(FastEuler):
    def mix(self,T):
        # Group Laurent numerators without splitting signs of a or V.
        W=defaultdict(dict);k0=self.E.var
        for (p,k),v in T.items():
            if not v.length():continue
            e=[0]*len(names);F=[];G=[]
            for i,u in p:
                if degrees[i][k0]:F.append((i,u))
                elif len(P[i])==1:
                    j=degrees[i].index(1);e[j]=u
                else:G.append((i,u))
            W[tuple(F),k,tuple(G)][tuple(e)]=v
        R=[]
        for (f,k,g),raw in W.items():
            base=tuple(min(q)for q in zip(*raw))
            base_mon=tuple((ident(x),i) for x,i in zip(__import__('v20rvjet_euler').C.gens(),base)if i)
            v={}
            for e,val in raw.items():
                p=tuple(i-j for i,j in zip(e,base))
                for j,z in enumerate(val.coeffs()):
                    if z:v[p+(j,)]=z
            R.append((f,k,monadd(g,base_mon),pool.from_dict(v)))
        return R

class Mobius(Compact,Mixed):pass
