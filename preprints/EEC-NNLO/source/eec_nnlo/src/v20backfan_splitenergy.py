"""Laurent extraction of a split jet. Lift gamma and Euler functions for eta=b*tau."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
import v20backgap01_energy as g
from v20rvjet_rat import Q,Mat,s,mat,Series,ctx
from v20rvjet_astage import grouped
from v20input import results,colors
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb
import json,gzip,time,sys
ctx.threads=1

def stack(*A):return s.Matrix.vstack(*A)
def lift(M,v):
    return s.diag(*[M]*4)+s.kronecker_product(s.Matrix(4,4,lambda i,j:v if j==i+1 else 0),s.eye(M.rows))
def invaxis(A,c,V,d):
    p=next((A[i,i]for i in range(d)if A[i,i]),1)
    H=A/p
    assert H*H==H
    Q0=s.eye(d)-H
    w=[V[i*d:i*d+d,:]for i in range(4)]
    return stack(*(Q0*w[i]/c+sum(((-c)**(j-i-1)/p**(j-i)*H*w[j]for j in range(i+1,4)),s.zeros(d,1))for i in range(4)))

class Energy4(g.Energy):
    def __init__(self,tag,par=(2,1)):
        super().__init__(tag,par)
        a,c=par
        M=[lift(z,q)for z,q in zip(self.raw,(a,-a,a-c,c,0,0))]
        self.Z,self.T=M[2:],g.push(M)
        self.M=[None,tuple(map(mat,self.Z)),tuple(map(mat,self.T))]
    def init(self,cap):
        d=self.d;a,c=self.par
        V=stack(s.zeros(3*d,1),s.ones(d,1))
        seeds=[g.split(V)]+[{}]*cap
        out=[]
        for n in range(cap+1):
            R0,R1=g.regular(self.M[1][:2],seeds,n)
            start=V if n==0 else s.zeros(4*d,1)
            end=(start+self.Z[0]*R0+self.Z[1]*R1).applyfunc(s.expand)
            Y0=stack(R0[d:,:],s.zeros(d,1))+invaxis(self.raw[2],a-c,start,d)
            Y1=stack(R1[d:,:],s.zeros(d,1))-invaxis(self.raw[3],c,end,d)
            y=stack(Y0,Y1,s.zeros(8*d,1)).applyfunc(s.expand)
            assert (self.Z[0]*Y0+self.Z[1]*Y1).applyfunc(s.expand).is_zero_matrix
            out.append(y)
        return out
    def periods(self,cap=5):
        d=self.d;a,c=self.par
        Y=self.init(cap)
        seeds=[];rem=[]
        for y in Y:
            r=y/a
            v=self.T[0]*r
            direct=stack(*[stack(y[(j+1)*d:(j+4)*d,:],s.zeros(d,1))for j in (0,4,8,12)])
            assert (v-direct).applyfunc(s.expand).is_zero_matrix
            seeds.append(g.split(v));rem.append(r)
        T1=self.T[1].inv()
        rows=[]
        for k in range(cap+1):
            H=g.regular(self.M[2],seeds,k)
            H[0]+=rem[k]
            endpoint=sum((m*x for m,x in zip(self.T,H)),s.zeros(16*d,1)).applyfunc(s.expand)
            H[1]-=T1*endpoint
            assert sum((m*x for m,x in zip(self.T,H)),s.zeros(16*d,1)).applyfunc(s.expand).is_zero_matrix
            rows.append(stack(*H).applyfunc(s.expand))
        return rows
    def reduceall(self,order,verbose=False):
        tab=map(json.loads,gzip.open(results/f'v20backfan_splitpack_{order}.jsonl.gz'))
        marker,D=next(tab)
        assert marker=='D'
        d0=min(i+j for i,j,x in D)
        coeff=defaultdict(lambda:[Q(0)]*8)
        for tag,c,h,p,z in tab:
            if tag!=self.tag:continue
            for i,j,x in z:
                assert i+j>=d0-3
                if i+j<=d0+2:coeff[tuple(p),h+j*self.d,c][i+j-d0+3]+=Q(x)
        Y={k:Series(v,prec=8) for k,v in coeff.items()if any(v)}
        del coeff
        for stage in (1,2):Y=grouped(stage,self,Y,verbose)
        assert all(not p for p,i,c in Y)
        return {(i,c):v for (p,i,c),v in Y.items()if v.length()},D

def mul(A,B,cap):
    C=defaultdict(lambda:s.S.Zero)
    for (i,j),x in A.items():
        for (k,l),y in B.items():
            if i+k<=cap and j+l<=3:C[i+k,j+l]+=x*y
    return {k:s.expand(v)for k,v in C.items()if v}

def pref(tag,D,cap):
    # exp(-3 gamma b) / [2(1+b) Gamma(1+b)], outer G, Beta, and angular G or E.
    z=[(1,1),(2,0),(-2,-1),(2,2)]
    w=[(3,1),(2,1),(1,0)]
    if tag!='E':z.extend([(1,0),(1,0)]);w.append((2,0))
    assert sum(i for i,j in z)-sum(i for i,j in w)==-3
    L={}
    for n in range(2,cap+1):
        for j in range(min(n,3)+1):
            q=sum(a**(n-j)*b**j for a,b in z)-sum(a**(n-j)*b**j for a,b in w)
            if q:L[n,j]=(-1)**n*s.zeta(n)*comb(n,j)*q/n
    P={(0,0):s.S.One};V=P
    for i in range(1,cap//2+1):
        V={k:v/i for k,v in mul(V,L,cap).items()}
        for k,v in V.items():P[k]=P.get(k,0)+v
    d0=min(i+j for i,j,q in D)
    A={(i+j-d0,j-1):s.Rational(q)for i,j,q in D if i+j<=d0+cap and j<=4}
    assert all(j>=0 for i,j in A)
    A=mul(A,{(0,0):s.Integer(2),(1,0):s.Integer(2)},cap)
    F={}
    for i in range(cap+1):
        for j in range(4):
            F[i,j]=s.expand((P.get((i,j),0)-sum(v*F.get((i-k,j-l),0)for (k,l),v in A.items()if k+l))/A[0,0])
    return F

def contract(E,basis,table,D,cap=5,degree=0):
    F=pref(E.tag,D,cap);d=E.d
    Y=defaultdict(lambda:s.S.Zero)
    for (i,col),v in table.items():
        for j in range(4+degree-i//d%4):
            idx=i+(j-degree)*d
            for n,q in enumerate(v.coeffs()):
                if not q or n>cap:continue
                for l in range(cap+1-n):
                    z=basis[l][idx]
                    if z:Y[col,n+l,j]+=s.Rational(str(q))*z
    out=defaultdict(lambda:s.S.Zero)
    for (col,n,j),v in Y.items():
        for m in range(cap+1-n):out[col,n+m-5]+=F[m,j]*v
    return {k:s.expand(v)for k,v in out.items()if v}
def packed(C):return [[colors[i],j,str(v)]for (i,j),v in sorted(C.items())if v]

def run(tag,orders=(3,2),cap=5):
    tm=time.time()
    E=Energy4(tag)
    K=E.periods(cap)
    print(tag,'basis',len(K),round(time.time()-tm,2),flush=True)
    out={}
    poles={}
    for k in orders:
        z,D=E.reduceall(k,True)
        print(k,tag,len(z),Counter(v.valuation()for v in z.values()),round(time.time()-tm,2),flush=True)
        C=contract(E,K,z,D,cap)
        out[k]=packed(C)
        poles[k]={j:packed(contract(E,K,z,D,cap,j))for j in (-3,-2,-1)}
        print('triple',k,tag,[v for v in poles[k][-3]if v[1]==-5],flush=True)
        print(k,tag,'highest',[(a,b,c)for a,b,c in out[k]if b<=-4],round(time.time()-tm,2),flush=True)
    E.clear()
    (results/f'v20backfan_splitpoles_{tag}.json').write_text(json.dumps(poles,indent=1)+'\n',encoding='utf8')
    (results/f'v20backfan_splitenergy_{tag}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    for tag in sys.argv[1:]or ['G','C','E']:run(tag)
