"""The last two positive axes may introduce an extra pole at -2 or -1/2."""
from v20rfseven_guard import install
if __name__=='__main__':install(854)
from v20backrrone_smart import *
from v20stage import join
from v20vseries_uvred import reduce,TARGET,WEIGHT
from v20vseries_half import mul
from flint import fmpq as Q

class HalfStage(Stage):
    def boundary(self,C,Z):
        n=self.n
        F=C;Y=[zero(n,C.ncols())for _ in range(self.s)]
        past={0}
        for group in self.flags:
            present={i+1 for i,t in group}
            def layers(indices):return sum((self.M[j]for j in indices),zero(n))
            after=past|present
            ratios={t for _,t in group if t!=1}
            assert len(ratios)<=1 and ratios<={Q(2),Q(1,2)},group
            special={i+1 for i,t in group if t!=1}
            F,W=Z.integrals(layers(past),-layers(after),F,layers(special),Q(1,2)in ratios)
            for j in past:Y[j]+=W[0]
            for j in after:Y[j]-=W[1]
            for j in special:Y[j]+=W[2]
            past=after
        Y[0]+=self.D0*C
        q=self.D1*F
        V=join(*[y-q for y in Y],*([self.P1*F]if self.r1 else []))
        assert self.H0*V==self.P0*C
        return V

class Half:
    kind=HalfStage
    N=4
    w=WEIGHT
    l=sy.log(2)
    basis=(sy.S.One,sy.zeta(2),sy.zeta(3),sy.zeta(2)**2,l,l**2,l**3,
           sy.zeta(2)*l,l**4,sy.zeta(2)*l**2,sy.zeta(3)*l,sy.polylog(4,sy.Rational(1,2)))
    def translate(self,X,N):
        D,C,V=X
        from v20backrrone_compact import recombine
        V=recombine(D,V)
        assert N<=5
        if N==5:assert not any(any(m.tolist()[0])for w in V.values()for m in w.values())
        Y=Mat(C.nrows(),12)
        for i,row in enumerate(C.tolist()):
            for j,u in enumerate((1,6,1,36)):Y[i,j]=row[j]*u
        return D,Y,V

    @cache
    def action(self,w):
        n=len(w);m=Mat(12,12)
        for i,e in enumerate(WEIGHT):
            if n+e>4:continue
            terms=reduce(mul({w:1},TARGET[i]))
            for j,r in terms.items():m[i,j]=Q(str(r))
        return m
    def integrals(self,M0,M1,F,M2,reverse):
        active=(M0,M1,M2)
        W=[zero(F.nrows(),12)for _ in active]
        def step(U,w):
            for i,g in enumerate(active):
                word=(i,)+w
                q=word
                if reverse:
                    q=tuple(1-j if j!=2 else 2 for j in reversed(word))
                h=self.action(q)
                if h:
                    if reverse and len(word)%2:W[i]-=U*h
                    else:W[i]+=U*h
                if len(word)<4 and g:
                    y=g*U
                    if y:step(y,word)
        step(F,())
        return F+sum((g*u for g,u in zip(active,W)),zero(F.nrows(),12)),W

PLANS={
 'A3_C1_C4':(((0,1,2,0),(0,1,2)),(2,3,0,1)),
 'A1_A3_C7':(((0,0,2,1),(1,0,2)),(2,3,0,1)),
 'A1_A2_C7':(((1,0,1,2),(1,0,2)),(2,3,1,0)),
 'A1_A6_C2':(((1,0,1,2),(1,0,2)),(2,3,1,0)),
 'A1_A6_C7':(((0,1,0,2),(1,0,2)),(2,3,0,1)),
}
def compute_half(k,name,fs,rows,backend):
    path=results/f'v20backrrone_d4_{k}_{name}.json'
    if path.exists():return
    plan,order=PLANS[tag(fs)]
    print(k,name,plan,order,flush=True)
    h,f,A,g=shape(fs,rows)
    M=tangent(plan)
    def go(h,A,ids):return changed(h,A,ids,M,order)
    out=stage_eval(h,f,A,g,True,chart=go,backend=backend)
    print('ready',len(out),[a['-4']for a in out.values()],flush=True)
    path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    backend=Half()
    k=int(sys.argv[1])
    T={n:(fs,rows)for n,fs,rows in inputs(k)}
    for name in sys.argv[2:]:
        if name in T:compute_half(k,name,*T[name],backend)
