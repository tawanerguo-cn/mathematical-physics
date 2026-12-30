"""Eliminate a pair of masks differing by a single detector before ray integration."""
from v20rhard_fast import *
class Adjacent(Ordinary):
    def __init__(self,e,pair,u,gauge=4):
        a,b=pair
        assert a&28==b&28 and (a^b)in(1,2) and (a&28).bit_count()>=2 and u in pair
        e1=tuple(sorted([z for z in e if z not in pair]+[u]))
        super().__init__(e1,gauge)
        self.original=Counter(e);self.old=sorted(set(e))
        self.pair=pair;self.choice=u
        E=sum(self.C['r'][i]for i in vset(u))
        R,A,B,D,H=self.forms
        # Noninteger slopes are unchanged. The edge sum E is purely rational.
        if any(k not in self.D for k,l in facts(E)):
            for k,l in facts(E):self.D.setdefault(k,zero(1))
            self.K=Set(self.D)
            self.unit={f:self.K.product([(P,1)])for f,P in enumerate([*self.forms,*self.g[:2],*self.axes.values()])}
        self.Ep=self.K.product([(E,1)])
        self.support=getset([*self.forms,E])
    def expression(self,T):
        B=defaultdict(Rat);s=0
        for ((a,b,d),v),p in T.items():
            vals=dict(zip(self.old,v[2:]))
            K=tuple(self.original[i]+vals[i]for i in self.pair)
            for w,l,U,V,W in diff(self.pair,self.choice,K):
                assert not W
                shape=v[:2]+tuple((l-1)if i==self.choice else vals[i]for i in self.masks)
                key,c,den,pole=self.weight(shape,a,b,d)
                for h,r,extra in ((1,a,U),(2,b,V)):
                    m=sum(self.count[i]+vals[i]for i in self.s if i&3==h)
                    for j in range(m+1,m+extra+1):
                        if j==r:c/=2;pole+=1
                        else:den*=Poly([r-j,2])
                assert pole<=2
                s=max(s,pole)
                for unit,exp in ((self.Ep,-U-V),(self.unit[1],U),(self.unit[2],V)):
                    if exp:
                        c0,key=mul((Q(1),key),power(unit,exp));c*=c0
                B[key]+=Rat([0]*(2-pole)+(p*(c*w)).coeffs())/Rat(den.coeffs())
        return {k:Poly(v.coeffs()[2-s:])for k,v in B.items()if v},s
def options(e,gauge=4):
    _,p,h=group(e)
    for a,b in combinations(p+h,2):
        if (a^b)not in(1,2):continue
        pair=(a,b);branches=[]
        for u in pair:
            A=Adjacent(e,pair,u,gauge)
            v,diag=fullorder(A.support,A.active,True,20,8)
            if v and v[0]==0:branches.append(dict(pair=pair,endpoint=u,order=v[3],cost=v[1]))
        if len(branches)==2:yield sum(b['cost']for b in branches),branches
def solve_adjacent(X,branches,gauge,transport=transfer,show=False,normalize=False):
    H=defaultdict(lambda:defaultdict(int));out=[]
    for branch in branches:
        pair=tuple(branch['pair']);u=branch['endpoint'];S=[];shift=0;D=None
        for (e,c),T in X.items():
            C=Adjacent(e,pair,u,gauge)
            if D is not None:assert C.D==D
            D=C.D
            E,s=normalized(C,e,T)if normalize else C.expression(T)
            if E:shift=max(shift,s);S.append((c,E,s))
        totals=defaultdict(lambda:defaultdict(Poly))
        for c,E,s in S:
            for m,p in E.items():totals[c][m]+=p.left_shift(shift-s)
        combined={c:{m:p for m,p in Q0.items()if p}for c,Q0 in totals.items()}
        V,prof=cautious(D,combined,shift,branch['order'],False,show,transport)
        for c,R in V.items():
            for j,y in R.items():H[c][j]+=y
        out.append(dict(plan=branch,explicit=shift,fused=False,profile=prof))
    return {str(c):{str(j):str(sy.expand(v))for j,v in sorted(G.items())if sy.expand(v)}for c,G in sorted(H.items())},out
if __name__=='__main__':
    for k,o in orbits().items():
        if o['cost']<32:continue
        e=o['members'][k][0]
        P=list(options(e,o['gauge']))
        if P:print(k,o['cost'],[(q,z[0]['pair'])for q,z in P],flush=True)
