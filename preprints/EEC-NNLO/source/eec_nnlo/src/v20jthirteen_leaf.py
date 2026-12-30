"""Separate a negative leaf power from a nested energy denominator before changing the transfer."""
from v20tree import fkey, Rat, plus
from v20fraction import FractionChart
from collections import defaultdict


class LeafBase(FractionChart):
    pole=False
    def lean(self,T):
        assert self.J in ((5,), (6,))
        a=self.K.lookup[fkey(self.x[2])]
        h=self.K.lookup[fkey(self.add[0])]
        c,eta=self.K.product([(self.add[0]-self.x[2],-1)])
        V=defaultdict(Rat)
        for k,t in T.items():
            assert k[h]==-1 and k[a]>=-1
            if k[a]>=0:
                if not self.pole:V[k]+=t
            else:
                d=list(plus(k,eta))
                d[h if self.pole else a]+=1
                V[tuple(d)]+=t*c*(1 if self.pole else -1)
        assert V
        return super().lean({k:v for k,v in V.items() if v})


class LeafOnly(LeafBase):
    pole=True


class LeafExternal(LeafBase):
    pass


if __name__=='__main__':
    from v20jthirteen import ctx,audit0,search0
    from v20jseven_path import paths
    ctx.cap=14
    for p,J in [((1,4),(6,)),((3,4),(5,))]:
        for T in [LeafOnly,LeafExternal]:
            R=T((13,15),p,J)
            D,E=R.lean(R.expression(0))
            V=paths(D,tuple(sorted(R.vars)))
            print(p,J,T,len(E),V[:1])
            if V:print(audit0(D,E,V[0][1]))
