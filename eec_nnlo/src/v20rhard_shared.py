"""Split a repeated all-spectator mass into two endpoint branches.
The slope at the second knot is either detector alpha or detector beta.
"""
from v20rhard_fast import *
class Common(Ordinary):
    def __init__(self,e,u,gauge=4):
        h=group(e)[2]
        assert len(h)==2 and h[0]==28 and u in h
        new=tuple(i for i in e if i<28)+(u,)
        super().__init__(new,gauge)
        self.orig=Counter(e);self.end=u;self.both=h
    def expression(self,T):
        B=defaultdict(Rat);s=0
        for ((a,b,d),v),p in T.items():
            k=tuple(self.orig[i]+j for i,j in zip(self.both,v[-2:]))
            for w,l,U,V,W in diff(self.both,self.end,k):
                assert not W
                # Use a temporary detector-only singleton on the gauge leg.
                # Its shift is implemented directly by the Gamma ratio below.
                shape=v[:-2]+(l-1,)
                key,c,den,pole=self.weight(shape,a,b,d)
                K={i:self.count[i]+j for i,j in zip(self.masks,shape[2:])}
                for h,r,extra in ((1,a,U),(2,b,V)):
                    m=sum(K[i]for i in self.s if i&3==h)
                    for j in range(m+1,m+extra+1):
                        if j==r:c/=2;pole+=1
                        else:den*=Poly([r-j,2])
                assert pole<=2
                s=max(s,pole)
                for j,exp in ((0,-U-V),(1,U),(2,V)):
                    if exp:
                        c0,key=mul((Q(1),key),power(self.unit[j],exp));c*=c0
                B[key]+=Rat([0]*(2-pole)+(p*(c*w)).coeffs())/Rat(den.coeffs())
        return {k:Poly(v.coeffs()[2-s:])for k,v in B.items()if v},s
def candidates(key):
    o=orbits()[key];e=o['members'][key][0]
    if group(e)[2][:1]!=(28,)or len(group(e)[2])!=2:return []
    out=[]
    for u in group(e)[2]:
        C=Common(e,u,o['gauge'])
        v,diag=fullorder(C.C['polys'],C.C['active'],True,20,8)
        if not v or v[0]:return []
        out.append(dict(endpoint=u,order=v[3],cost=v[1]))
    return out
def compute_common(key,L,info,show=False,transport=transfer):
    ctx.cap=max(ctx.cap,18)
    start=time.monotonic();o=orbits()[key]
    branches=candidates(key);assert branches
    src=source(key,L)
    data0=[];H=defaultdict(lambda:defaultdict(int))
    for branch in branches:
        u=branch['endpoint'];S=[];shift=0;D=None
        for (e,c),T in src.items():
            C=Common(e,u,o['gauge'])
            if D is not None:assert C.D==D
            D=C.D
            E,s=C.expression(T)
            if E:shift=max(shift,s);S.append((c,E,s))
        totals=defaultdict(lambda:defaultdict(Poly))
        for c,E,s in S:
            for m,p in E.items():totals[c][m]+=p.left_shift(shift-s)
        combined={c:{m:p for m,p in Q0.items()if p}for c,Q0 in totals.items()}
        V,prof=cautious(D,combined,shift,branch['order'],False,show,transport)
        for c,X in V.items():
            for j,y in X.items():H[c][j]+=y
        data0.append(dict(plan=branch,explicit=shift,fused=False,profile=prof))
    out={str(c):{str(j):str(sy.expand(v))for j,v in sorted(G.items())if sy.expand(v)}for c,G in sorted(H.items())}
    return dict(key=key,seed=o['seed'],gauge=o['gauge'],members=info,branches=data0,b=out,seconds=round(time.monotonic()-start,3))
if __name__=='__main__':
    for k,q in orbits().items():
        if q['cost']>=24:
            v=candidates(k)
            if v:print(k,q['cost'],v,flush=True)
