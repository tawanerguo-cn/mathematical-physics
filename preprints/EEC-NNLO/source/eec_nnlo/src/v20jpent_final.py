"""Final two energy integrations of pinch 3 in dlog coordinates."""
from v20jpent_eik import *
from v20rvjet_apush import BoxEuler,delta,addterm
from v20rvjet_aweight import cv
from v20rvjet_afinal import Gt,inv,split,assemble
from v20rvjet_period import moments,mat
class PentaEuler(BoxEuler):
    def __init__(self,j):
        self.j=j
        E=matrices(j)
        root=E[2:];d=21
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
        v=[kron(w[:7,:],s.Matrix([1,0,0]))for w in angular0(self.j)]
        K=moments(self.Z[0],self.Z[1],v)
        return [u.col_join(s.zeros(u.rows,1))for u in K]
    def lower(self,raw):
        r={(p,k,G):cv(v)for (p,k,G),v in raw.items()}
        for stage in [1,2]:
            out={};nz=(2 if stage==1 else 0)
            for (pow,k,G),coeff in r.items():
                for (h,ex),v in self.reduce(stage,pow[nz:],k).items():
                    leading=pow[:nz]+((0,)if stage==1 else ())
                    addterm(out,(add(leading,ex),h,G),v*coeff)
            r={k:v for k,v in out.items()if v.length()}
            print('IBP',self.j,stage,len(r),min((v.valuation()for v in r.values()),default=0),flush=True)
        return {(h,G):v for (pw,h,G),v in r.items()}
def solve(j):
    import v20hard
    s0=time.time()
    D=PentaEuler(j);Y=D.boundary()
    print('initial',j,time.time()-s0,flush=True)
    blocks={}
    for e in [7,14]:
        blocks[e]=D.lower(term3(e,j))
    D.clear()
    level=6-min(v.valuation() for r0 in blocks.values()for v in r0.values())
    print('level',level,'t',time.time()-s0,flush=True)
    assert level<=5
    engine=v20hard._private('v20rvjet_afinal')
    engine.boundary=lambda j0:(D,Y)
    engine.readstash=lambda E,j0:blocks[E]
    K=engine.high(j,level)
    for e in blocks:
        v=defaultdict(lambda:s.S.Zero)
        for (i,g),q in blocks[e].items():
            for n,r in enumerate(q.coeffs()):
                if not r:continue
                assert n>=7-len(K),(n,len(K))
                for h in range(7-n):
                    v[n+h-5]+=s.Rational(str(r))*sum(reg(g)[l]*K[h-l][i]for l in range(h+1))
        v={i:s.expand(c)for i,c in v.items()}
        write(e,'cut3det'+str(j),v)
    print('time',time.time()-s0,flush=True)
if __name__=='__main__':
    for j in list(map(int,sys.argv[1:]))or [0,1,2]:solve(j)

