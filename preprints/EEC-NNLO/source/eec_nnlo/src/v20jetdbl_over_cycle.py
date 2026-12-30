"""Independent check of 124,126 by replacing the quadratic angle insertions with linear ones."""
from v20cycleface import *
from v20jfull_linear import lower
from v20cycleforest import record

class CycleLinear(Cycle):
    def expression(self,data):
        C=defaultdict(Rat)
        a0=self.k+self.ell*self.p
        a1=self.ell*self.q
        b0=self.p
        b1=self.q
        fr=self.w+self.ell*self.v
        fs=self.v
        tilt=self.eta-self.xi
        mu=[a0-a1-tilt*fr,b1-b0+tilt*fs]
        cov=[[self.w+self.ell**2*self.v+fr**2,-self.ell*self.v-fr*fs],[-self.ell*self.v-fr*fs,self.v+fs**2]]
        Kern={}
        for n,X,D,z,i in data:
            H,R=D[1],D[2]
            assert D[0]==D[3]==D[4]==-1 and R+H<=3
            d=self.n-R-H
            a=X[2]+2-R;b=X[3]+2-H
            assert min(a,b)>=0
            G=Rat([0]*n+[z])*Rat(gamma(d+3).coeffs())
            if D not in Kern:
                p=Rat([1+d,-2])
                V=mu[0]**R*mu[1]**H*self.Det**(-1-self.n)*rise(p,R+H)
                indices=[0]*R+[1]*H
                for j0 in range(len(indices)):
                    for k0 in range(j0):
                        h=cov[indices[j0]][indices[k0]]
                        if len(indices)==3:h=h*mu[indices[3-j0-k0]]
                        V=V+h*self.Det**(-self.n)*(2*rise(p,R+H-1))
                Kern[D]=V
            V=self.x**(X[0]+2)*self.y**(X[1]+2)*self.r**a*self.z**b*self.keep**(X[3]+1)
            V=V*Kern[D]*self.S**(1-self.n)*self.E**(-5)*self.W**(-len(self.J))*self.U**(3-self.n+X[1])
            for exp,q in V.D.items():C[exp]+=q*G
        return (Expr(C)*self.jac).D

def run(job,probe=False,show=False):
    ctx.cap=15
    key=jobs[job]
    J,L=orient(key,4)
    idx=L[0][-1]
    print('case',idx,J,len(L),flush=True)
    out=results/f'v20jetdbl_over_audit{idx}.json'
    S=CycleLinear(key[0],J)
    order=(2,6,4,0,7,3,8)
    E=S.expression(L)
    tests=audit(S.D,E,order)
    bad=[z for z in tests if not z[1]and z[2]<=0]
    V=lower(L)
    if probe:
        for p,X in V.items():
            k=key[0],p,J
            from v20fraction import FractionChart
            from v20star import Star
            B=(FractionChart if 4 in p else Star)(*k)
            D,T=B.lean(B.expression(4,X))
            o=B.paths(D);print(k,len(X),len(T),o[:1])
            if o:audit(D,T,o[0][1])
        return
    assert not bad
    units=[]
    for p,X in V.items():
        if not X:continue
        print('start',p,len(X),flush=True)
        units.append(record((key[0],p,J),4,X,show))
        print('tree',p,units[-1]['b'].get('-3'),flush=True)
    V=normalise(action(S.D,vectors(E,9),order,mzv(8),9,show),7)
    units.append(dict(I=key[0],p=key[1],J=J,terms=len(E),order=order,chart='CycleLinear',b={str(k):str(v)for k,v in V.items() if v}))
    ans=defaultdict(int)
    for row in units:
        for k,v in row['b'].items():ans[k]+=sy.sympify(v)
    ans={k:str(sy.expand(z))for k,z in ans.items()if sy.expand(z)}
    ref=json.loads((results/f'v20cycleface_{idx}_4.json').read_text(encoding='utf8'))['corrected']
    diff={k:str(z)for k in sorted(set(ans)|set(ref))if (z:=sy.expand(sy.sympify(ans.get(k,0))-sy.sympify(ref.get(k,0))))}
    print(idx,ans,diff,flush=True)
    out.write_text(json.dumps(dict(components=units,b=ans,difference=diff),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    for j in range(2):run(j,'probe'in sys.argv,'show'in sys.argv)

