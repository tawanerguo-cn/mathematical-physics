"""Schwinger transform of the two internal-gap tensor."""
from v20backgap12_pre import *
from flint import fmpq_mpoly_ctx as Ctx
from math import factorial,prod
from itertools import chain
idx=tuple(range(7))+tuple(range(14,21))
def split(t):
    if t[6]<0 and t[20]<0:
        return [(x,w)for x,w in split(touch(touch(t,7,1),14,1))]+[(x,-w)for x,w in split(touch(t,21,1))]
    return [(t,1)]
def families(k,spl=True):
    grouped=defaultdict(lambda:P([]))
    for (c,t),w in reflected(k).items():
        for s,h in (split(t) if spl else [(t,1)]):
            if not connected(s):continue
            m=min((tuple(i for i in idx if u[i]<0),u)for u in (permute(s,p)for p in perms))
            if not any(i<7 for i in m[0]):continue
            grouped[m[0],c,m[1]]+=w*h
    out=defaultdict(list)
    for (fs,c,t),v in grouped.items():
        if v:out[fs].append((c,t,v))
    return out
def tag(fs):return '_'.join('ABC'[j//7]+str(j%7+1) for j in fs)
class H:
    def __init__(self,fs):
        self.fs=fs
        self.r=Ctx.get(tuple(['r','s',*['l'+str(f)for f in fs[1:]],'b']))
        R,S,*vari=self.r.gens()
        self.b=vari[-1]
        self.e=self.r.constant(1)
        self.l=[self.e]+vari[:-1]
        self.v=[self.e,R,S]
        self.B=[sum(x for x,y in zip(self.v,t)if y)for t in vec[1:]]
        L=[self.r.constant(0)for _ in range(6)]
        for n,i in enumerate(fs):
            for j,w in enumerate(vec[i%7+1]):
                if w:L[j+3*(i>=14)]+=self.l[n]
        self.L=L

        # Indices 0,1,2 are A_i. 3,4,5 denote C_jk, i absent.
        x=self.v
        U={(0,1,2):self.e};V={}
        for k in range(3):
            i,j=[z for z in range(3)if z!=k]
            V[(i,j)]=x[k]
            V[(k,3+k)]=(x[i]+x[j])**2
            for l in (i,j):
                U[(k,l,3+k)]=x[l]
                V[(l,3+k)]=x[k]*x[l]
            V[(i+3,j+3)]=x[k]*self.B[6]**2
            for l in range(3):U[(l,i+3,j+3)]=x[k]*x[l]
        self.forms=(U,V)
        self.U,self.V=[self.partial(T,())for T in self.forms]
        self.der={}
    def partial(self,T,inds):
        if len(set(inds))<len(inds):return self.r.constant(0)
        return sum((coef*prod(self.L[i]for i in key if i not in inds)
                    for key,coef in T.items()if all(i in key for i in inds)),self.r.constant(0))
    def scalar(self,c,inds):
        # coefficients of P^{s-i}(-s)_i in (-d)^n P^s
        if not inds:return (self.e,)
        key=c,inds
        if key in self.der:return self.der[key]
        out=[self.r.constant(0)for i in range(1+len(inds))]
        for mask in range(1,1<<len(inds),2):
            a=tuple(k for j,k in enumerate(inds)if mask>>j&1)
            f=self.partial(self.forms[c],a)
            if not f:continue
            g=tuple(k for j,k in enumerate(inds)if not(mask>>j&1))
            for i,t in enumerate(self.scalar(c,g)):
                if t:out[i+1]+=(-1)**(len(a)-1)*f*t
        self.der[key]=tuple(out)
        return self.der[key]

    def terms(self,d):
        for mask in range(1<<len(d)):
            i=self.scalar(0,tuple(k for j,k in enumerate(d)if mask>>j&1))
            j=self.scalar(1,tuple(k for j,k in enumerate(d)if not(mask>>j&1)))
            for n,x in enumerate(i):
                if x:
                    for m,y in enumerate(j):
                        if y:yield n,m,x*y
    def basis(self,rows):
        # Universal powers U^{-R+2b} V^{R-1-3b}. Denote R=k_eff-2.
        basis=[]
        if not self.U or not self.V:return
        for c,t,w in rows:
            m=tuple((i%7+1).bit_length()-1+3*(i>=14)
                    for i in idx if t[i]>0 for _ in range(t[i]))
            assert all((j%7+1) in D for j in idx if t[j]>0)
            R=-sum(t[i]for i in idx)-2
            q=prod(self.l[j]**(-t[i])/factorial(-t[i]-1)for j,i in enumerate(self.fs))
            q*=sum(w[j]*self.b**j for j in range(w.degree()+1))
            for i,j,d in self.terms(m):
                basis.append((c,R,R+i,1-R+j,t[7:14],q*d))
        return basis
    def expand(self,rows):
        basis=self.basis(rows)
        if not basis:return
        floor=min(o[2]for o in basis)
        U=max(o[2]for o in basis)
        V=max(o[3]for o in basis)
        B=tuple(max(0,-min(o[4][i]for o in basis))for i in range(7))
        num=defaultdict(lambda:self.r.constant(0))
        for c,R,u,v,w,z in basis:
            q=z*prod(a-2*self.b for a in range(floor,u))*prod(a+3*self.b for a in range(1-R,v))
            q*=self.U**(U-u)*self.V**(V-v)
            for i,f in enumerate(w):
                if f+B[i]:q*=self.B[i]**(f+B[i])
            num[c]+=q

        num={c:q for c,q in num.items()if q}
        if not num:return
        return num,floor,U,V,B
def interface(k,nmax=3,nmin=2):
    """Yield (name,num,floor,U,V,Bone,Bexp,u,v) for the radial FP integrals.
    num maps int color to an fmpq_mpoly. Last variable is b.
    Integrand in dlog(x): e^-2γb Γ(floor−2b) (r s)^(1+b) r^cη s^dη
        num[color] U^(2b−u) V^(−3b−v) / product(Bone[i]^Bexp[i]).
    Average over (c,d) = permutations((-2,3,-1),2) then take η constant term.
    """
    for fs,rows in sorted(families(k).items()):
        if not nmin<=len(fs)+1<=nmax:continue
        h=H(fs);ans=h.expand(rows)
        if ans:
            num,floor,u,v,a=ans
            yield tag(fs),num,floor,h.U,h.V,h.B,a,u,v
def run(k,split=True):
    td=time.perf_counter()
    fam=families(k,split)
    s0=Counter()
    for fs,rows in sorted(fam.items(),key=lambda z:(len(z[0]),z[0])):
        h=H(fs);r=h.expand(rows)
        if not r:continue
        num,floor,U,V,B=r
        key=tag(fs)
        n=sum(map(len,num.values()))
        print(key,len(rows),len(num),n,(floor,U,V),len(h.U),len(h.V),round(time.perf_counter()-td,1),flush=True)
        s0[len(fs)]+=n
    print('done',k,s0,time.perf_counter()-td,flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
