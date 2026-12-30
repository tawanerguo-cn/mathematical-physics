"""Additional simple-pair pole inside a mixed (0ij) mass, masks 5 and 13/21."""
from v20rec import Q,Ctx,read,indices,groups
from v20rec_exact import save,load,clear,beta,canonical,rf
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb,prod

P=Ctx.get(('a','l','v','r','b','U','Z'))
a,l,v,r,b,U,Z=P.gens()
w=v+l*r
x=(l,a*b,a*(1-b))
d=a*r
E=(w,d+U,1-U)
mij={(0,1):U,(0,2):w-U,(1,2):d}
def contraction(i,j):
    return 2*(E[i]*x[j]+E[j]*x[i]-2*x[i]*x[j]-mij.get(tuple(sorted((i,j))),0))

@lru_cache(None)
def detector(ix):
    if not ix:return {0:P.constant(1)}
    i=ix[0];others=ix[1:]
    out=defaultdict(lambda:P.constant(0))
    for k,t in detector(others).items():
        out[k]+=t*((1-2*Z)*x[i]+Z*E[i])
    for j,t in enumerate(others):
        for k,g in detector(others[:j]+others[j+1:]).items():
            out[k+1]+=g*contraction(i,t)*Z*(1-Z)
    return out

@lru_cache(None)
def U_moment(m):
    # U=w c. Conditional on b the angle c has axis offset l*r/w.
    out=defaultdict(lambda:P.constant(0))
    for j in range(m//2+1):
        out[j]=comb(m,2*j)*prod(range(1,2*j,2))*2**j*(b*(1-b)*l*r*v)**j*(v*b+l*r*(1-b))**(m-2*j)
    return out

@lru_cache(None)
def tensor(y,t,i,j):
    # X_1 has already been shifted by its pole.  i,j are nonnegative U and w-U powers.
    out=Counter()
    for k,T in detector(tuple(q for q,n in enumerate(y)for _ in range(n))).items():
        R=T*(1-b)**t*U**i*(w-U)**j
        for (A,L,V,R0,B,M,z),q in R.terms():
            for p,S in U_moment(int(M)).items():
                for (a1,l1,v1,r1,b1,_,_),g in S.terms():
                    key=(int(A+a1),int(L+l1),int(V+v1),int(R0+r1),int(B+b1),int(z),k,p)
                    out[key]+=q*g/2**k
    return [(key,c)for key,c in out.items()if c]

@lru_cache(None)
def row(m,C,ne):
    A0=m[1];A1=m[2]-C[2];A2=m[3]
    y=m[4:7];p=m[7]-C[7];q=m[8]-C[8];s=m[9]-C[9]
    assert p>=0 and q>=0
    out=Counter()
    for (A,L,V,R0,B,z,k,j),coef in tensor(y,A2,p,q):
        key=(m[0]-C[0]+z,A0+A1+A2-z,sum(y)-z,p+q+s+z-ne,
             A+A1+A2+s-1,L+A0,V,R0+s,B+A1,k,j)
        out[key]+=coef
    return [(key,c)for key,c in out.items()if c]

@lru_cache(None)
def fac(A,L,V,R0,B,k,j,f):
    # 1/(1-v+t*v), v^V=(1-(1-v))^V.
    # I_q = E[(d+r)^(q-1)] E[(1-v)^q / (1-v+t*v)].
    norm=Counter({(1,-1):f})
    norm.update(beta(2,1,A,L));norm.update(beta(1,1,B,0))
    norm.subtract(rf(1,k))
    norm.subtract(rf(1,j))
    out=[]
    for l in range(V+1):
        q=R0+l
        u=norm.copy()
        u.subtract(beta(2,1,q-1,0))
        u.update(beta(2,1,0,q))
        den,v=canonical(u)
        out.append((q,den,v*comb(V,l)*(-1)**l))
    return out

def compile_joint(T):
    out=defaultdict(lambda:Q(0))
    for idx,(e,U) in T.items():
        ix,counts,flag=indices(e)
        assert flag and counts[2]==1 and counts[7]==counts[8]==0
        for c,f,p,a,d in U:
            m=tuple(int(p[l])for l in ix)
            for (g,A,B,M,*tail),v in row(m,counts,e.count(28)):
                key=(idx,c,g,A,B,M,-e.count(29)-1,-e.count(30),*tail,f)
                out[key]+=v*Q(a,d)
    print('tensor',len(out),flush=True)
    def gen():
        for key,mul in out.items():
            if not mul:continue
            for q,den,v in fac(*key[8:]):
                yield ((*key[:8],(0,q,0)),den,v*mul)
    return clear(list(gen()))

if __name__=='__main__':
    from time import perf_counter
    start=perf_counter()
    T=compile_joint(read(groups['joint']))
    save('joint',T)
    print(len(T[1]),T[0].degree(),perf_counter()-start)
