"""Precomputed exact IBP of the Laurent part on the harmonic branches."""
from functools import lru_cache
import v20endFApoly as P
import v20endFAres as R
from v20rfamix_ang import harmonic,core,target
import gc,sys

class Layer(P.Layer):
    def __init__(self,*args):
        super().__init__(*args)
        V=self.engine
        M=self.M
        reduce_slow=M.reduce
        @lru_cache(None)
        def transfer(i,n,j):
            Q=reduce_slow({(i,n):(V.unit[1],{j:V.one})})
            T=V.empty
            for h,t in Q.items():
                T=V.merge(T,V.action(t,self.proj[h],False))
            return T
        def reduce(W):
            U=V.empty
            for (i,n),(d,p) in W.items():
                for j,a in p.items():
                    if not a:continue
                    x,Y=transfer(i,n,j)
                    D=V.plus0(x,d)
                    Q={k:(a*t)%V.BC for k,t in Y.items()}
                    U=V.merge(U,(D,V.shrink(Q)))
            return U
        self.precomputed=reduce
        self.reference=reduce_slow
        self.stats=transfer.cache_info

    def __call__(self,W,debug=False):
        V=self.engine
        C,A,F=self.output
        inp=[]
        for j,(d,p)in W.items():
            d=list(d)
            for i,k in enumerate(d):
                if k>0:
                    p*=self.input[1][i]**k
                    d[i]=0
            G=P.defaultdict(dict)
            for m,v in p.terms():
                m=tuple(map(int,m))
                G[m[-2]][m[:-2]+(m[-1],)]=v
            inp.append((j,d,{k:C.from_dict(T) for k,T in G.items()}))
        partial=self.M.apart(dict(rows=inp))
        U=self.precomputed(partial)
        if debug:
            T=self.reference(partial)
            ref=V.empty
            for i,t in T.items():ref=V.merge(ref,V.action(t,self.proj[i],False))
            assert not V.merge(ref,U,-1)[1]
            print('agreed',self.L.j,self.stats(),flush=True)
        d,B=U
        return {j:P.reducep(p,d,A)for j,p in B.items()if p}

def initialize():
    P.Layer=R.Layer=Layer

def run(case,c):
    initialize()
    if case==-2:
        from v20rfamix_face import evaluate
        return evaluate(c)
    if case==-1:
        from v20rfamix_core import evaluate
        return evaluate(c,True)
    return harmonic(case,c,show=True)

if __name__=='__main__':
    for key in sys.argv[1:]:
        run(*map(int,key.split(',')))
        gc.collect()
