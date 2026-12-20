"""Check polynomial shifts with the Gaussian exponential, including D_4^(-2)."""
if __name__=='__main__':
    from v20rfguard import guard
    guard(900)
from v20rmv_cut import colors,division,numerator,gaussian_rows,fullterms
from v20rnagsp_reduce import results,stamp
from flint import fmpq as F
from functools import lru_cache
from math import factorial,comb,prod
import json

def mono(X,p):
    return prod(z**int(n)for z,n in zip(X,p)if n)
def rat(q,b):
    return q.u(b)/q.v(b)
def rising(z,m):
    return prod(z+k for k in range(m))

def setup(cut):
    b=F(2,7)
    p,q=F(1,4),F(1,3)
    f=1-p-q
    x,y=F(2,9),F(1,3)
    r=1-x-y
    X=(p,q,f,x,y,r,1-x,1-y,1-r)
    a=[F(1,6),F(1,3),F(1,2)]
    a.insert(cut,F(0))
    tau=F(3,8)
    L=[sum(a[j:])for j in (1,2,3)]+[tau]
    E={(0,1):p,(0,2):q,(1,2):f,(0,3):x,(1,3):y,(2,3):r}
    U=sum(z*L[i]*L[j] for (i,j),z in E.items())
    V=tuple(-sum(z*L[i+j-h] for (i,j),z in E.items()if h in (i,j))for h in range(4))
    norm=p**2*q*f**2
    T=tuple(a[:cut]+a[cut+1:])

    @lru_cache(None)
    def pairings(k):
        # Coefficient of exp(t sum s_ij h_i h_j + sum V_i h_i), classified by pair count.
        if not any(k):return (F(1),)
        i=next(j for j,n in enumerate(k)if n)
        m=list(k);m[i]-=1
        out=[V[i]*w for w in pairings(tuple(m))]
        for j,n in enumerate(m):
            if not n or i==j:continue
            m[j]-=1
            for t,v in enumerate(pairings(tuple(m)),start=1):
                while len(out)<=t:out.append(F(0))
                out[t]+=n*E[min(i,j),max(i,j)]*v
            m[j]+=1
        return tuple(out)
    @lru_cache(None)
    def wick(u,k,t):
        # exp(t Delta/4) on U^u prod V_i^k_i from the generating function.
        return sum(w*comb(u,l)*U**l*t**(j+u-l)*rising(2+b+sum(k)-j+l,u-l)
                   for j,w in enumerate(pairings(k))for l in range(u+1))
    def raw(P,t):
        ans=F(0)
        for h,z in P.terms():
            assert not any(h[9:14])
            ans+=z*mono(X,h[:9])*wick(int(h[14]),tuple(map(int,h[15:19])),t)*(4+2*b)**int(h[19])
        return ans/norm
    def reduced(rows,squared,t):
        v=F(0)
        for (h,nu,eta,A),z in rows.items():
            j=1-eta+int(squared)-A
            assert j>=0
            v+=rat(z,b)*mono(X,h)*mono(T,nu)*tau**eta*t**j/factorial(eta)
        return v
    def direct(c,det):
        rows=fullterms(c,cut,det)
        v=F(0)
        for h,nu,eta,A,z in rows:
            if not h[-1]:
                v+=rat(z,b)*mono(X,h)*mono(T,nu)*tau**eta/factorial(eta)
        return v
    def measurement(det):
        i,j=((1,2),(0,2),(0,1))[det]
        Z=(x,y,r)
        a=Z[i]*Z[j]/E[i,j]
        h=sum(sum(z for edge,z in E.items()if l in edge and 3 not in edge)/Z[l]for l in (i,j))
        return a*(-6-8*b+(2+3*b)*h),a

    def compare(c):
        groups=[(0,False),(1,False)]+([(0,True)] if cut==3 else [])
        values={}
        for l,squared in groups:
            P=-numerator()[c,l] if squared else division(c,l)[0][cut]
            t=F(2,5)
            ref=raw(P,t)*(tau if squared else 1)
            z=reduced(gaussian_rows(c,cut,l,squared),squared,t)
            assert ref==z,(cut,c,l,squared,ref,z)
            values[l,squared]=raw(P,F(1))*(tau if squared else 1)
        for det in range(3):
            h,w=measurement(det)
            ref=h*values[0,False]+w*(values[1,False]+values.get((0,True),0))
            z=direct(c,det)
            assert ref==z,(cut,c,det,ref,z)
            fullterms.cache_clear()
        return [cut,c,len(groups),3]
    return compare
def main():
    log=[]
    for i in (0,3):
        compare=setup(i)
        for c in colors:
            log.append(compare(c))
            stamp('Wick',log[-1])
    doc=dict(b='2/7',p='1/4',q='1/3',x='2/9',y='1/3',alpha=['1/6','1/3','1/2'],tau='3/8',
         columns=['cut','color','exact_wick_t=2/5','exact_direct_measurement_t=1'],passed=log)
    (results/'v20rnagsp_wick.json').write_text(json.dumps(doc,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()

