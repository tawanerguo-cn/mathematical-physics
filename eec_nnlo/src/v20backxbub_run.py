"""Laurent endpoint transport for single-face bubbles."""
from v20rfseven_guard import install
if __name__=='__main__':install(850)
from v20backxbub import *
def initial(profile,cap):
    g=combine(norm()[1],gamma(((1,-1),))[1])
    J=reg(combine(g,gg((1,1),(2,))))
    K=reg(combine(g,gg((1,-1),())))
    z=profile[1]
    return pack([s.Matrix([J[n],J[n]-K[n] if z==9 else 0]if z else[J[n]])for n in range(cap+1)])
class Engine(BoxEuler):
    def __init__(self,profile):
        self.profile=profile
        self.M0=connection(profile)
        self.d=self.M0[0].rows
        self.W=push(self.M0)
        self.M=[None,tuple(mat(lift5(x))for x in self.M0[2:]),tuple(map(mat,push([lift5(x)for x in self.M0])))]
    def periods(self,cap):
        d=self.d
        A=axis(self.M0[2:4],initial(self.profile,cap),1,cap)
        B=[vert([vert([a[d*j:d*(j+1),:],b[d*j:d*(j+1),:],s.zeros(2*d,1)])for j in range(5)])for a,b in A]
        K=axis(self.W,B,2,cap)
        return [vert([x[4*d*j+d*t:4*d*j+d*(t+1),:]for x in H for t in range(4)for j in range(5)])for H in K]
    def run(self,T):
        for stage in (1,2):T=grouped(stage,self,T,False)
        cap=6-min(v.valuation()for v in T.values()if v.length())
        assert cap<=5
        K=self.periods(cap)
        V=defaultdict(lambda:s.S.Zero)
        d=self.d
        for (p,i,c),v in T.items():
            assert not p
            for n,q in enumerate(v.coeffs()):
                if not q:continue
                x=s.Rational(str(q))
                for j in range(7-n):
                    for h in range(4):
                        at=i+(1+h)*d
                        if i//(5*d)==at//(5*d):V[c,n+j-6,-1-h]+=x*K[j][at]
        self.clear()
        return {k:s.expand(v)for k,v in V.items()if s.expand(v)}
def main(k):
    t=monotonic()
    T,counts=generate(k)
    C=defaultdict(lambda:s.S.Zero)
    for profile,v in T.items():
        V=Engine(profile).run(v)
        for j,x in V.items():C[j]+=x
        print(profile,len(V),round(monotonic()-t,2),usage(),flush=True)
    terms=[[c,n,h,str(s.expand(x))]for (c,n,h),x in sorted(C.items())if s.expand(x)]
    print(len(terms),terms[:6])
    assert all(h>=-3 for c,n,h,x in terms)
    out=results/f'v20backxbub_{k}.json'
    out.write_text(json.dumps(dict(source_counts=[[G,n]for G,n in counts.items()],terms=terms),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main(int(sys.argv[1]))

