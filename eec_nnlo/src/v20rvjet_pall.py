"""Raw frozen-chart audit of third poles, all FFF chains."""
from v20rvjet_dirother import *
from math import fsum
from v20rvjet_assembly import fetch
import sympy as s
def records(N,T,source=catalog):
    dst=defaultdict(Q);top=defaultdict(Q)
    for order,b,D,terms,k,P,V,M,wl,lo,q,n,sel,L,S in source(N,T):
        size=8*abs(int(fmpz_mat(V[q].tolist()).det()))
        groups=defaultdict(list)
        for z in sel:
            if terms[z,-1]:continue
            f=tuple(int(a)for a in q if L[z,a]<=0)
            assert n[z]in (3,4)and all(L[z,a]==0 and S[a]!=0 for a in f)
            groups[f].append(z)
            if n[z]==4:
                for j in range(len(f)):groups[f[:j]+f[j+1:]].append(z)
        for f,idx in groups.items():
            fs=list(f)
            other=[int(t)for t in q if t not in f]
            pre=Q(size,prod(int(S[t])for t in f))
            weight=len(f)+1-b
            assert weight in (3,4)
            den=[];logs=[]
            for i,(p,m)in enumerate(zip(P,wl)):
                shift=({0:-8,5:1,6:-2}).get(i,0)
                if not m and not shift:continue
                z0=defaultdict(Q)
                for e,x in p.terms():
                    y0=np.array(e[:-1],dtype='int64')@V[q].T-M[q,i]
                    if any(y0[j]and t in f for j,t in enumerate(q)):continue
                    a=tuple(int(y0[j])for j,t in enumerate(q)if t not in f)
                    z0[a]+=x
                key=tuple(sorted(z0.items()))
                assert key and key[0][0]==(0,)*len(other)and key[0][1]==1
                if len(key)==1:continue
                if m:den.append((key,int(m)))
                if shift:logs.append((key,shift))
            den=tuple(sorted(den))
            for z in idx:
                h=tuple(int(L[z,t])for t in other)
                c=pre*D[z][1]
                if weight==3:
                    assert sum(t==0 for t in h)<=1
                    dst[den,h,0]+=c
                else:
                    assert min(h)>=1
                    top[den,h]+=c
                    dst[den,h,0]-=c
                    for i,t in enumerate(other):dst[den,h,i+1]+=c*int(S[t])
                    for g,l in logs:dst[den,h,g]+=c*l
    return {k:t for k,t in dst.items()if t},{k:t for k,t in top.items()if t}
def number(x):return float(x.numerator)/float(x.denominator)
@lru_cache(16)
def grid(n,d,log):
    x,w=np.polynomial.legendre.leggauss(n if not log else n*2)
    x=(x+1)/2;w=w/2
    u=list(np.meshgrid(*([x]*d),indexing='ij',sparse=True))
    v=list(np.meshgrid(*([w]*d),indexing='ij',sparse=True))
    if log:
        i=log-1;v[i]=v[i]*8*u[i]**7;u[i]=u[i]**8
    return u,prod(v)
def quadrature(D,n):
    groups=defaultdict(list)
    for (den,h,t),q in D.items():groups[den,len(h),t].append((h,number(q)))
    def ev(den,dim,t,num):
        log=t if type(t)==int else 0
        U,w=grid(n,dim,log)
        def val(block,drop=None):
            return sum(number(c)*prod(a**k for a,k in zip(U,h)if k)for h,c in block if drop is None or not h[drop])
        def integrand(drop=None):
            return prod(val(p,drop)**m for p,m in den)
        def numerator(drop=None):
            return sum(q*prod(a**(k-1)for a,k in zip(U,h)if k!=1)for h,q in num if drop is None or h[drop]==0)
        I=numerator()*integrand()
        for i in range(dim):
            if any(not h[i]for h,q in num):I=I-numerator(i)*integrand(i)
        if log:I=I*np.log(U[log-1])
        if type(t)==tuple:I=I*np.log(val(t))
        return float(np.sum(I*w))
    return fsum(ev(*key,num)for key,num in groups.items())
def run():
    C=fetch('v20jric_audit4_bulk')
    output={}
    for N,T in rows().items():
        name=''.join(map(str,N))
        start=time.time()
        D,t=records(N,T)
        sub=sum(map(s.Rational,C[name]))
        K=[quadrature(D,n)-float(sub)for n in (15,23)]
        L=quadrature({(a,b,0):q for (a,b),q in t.items()},20)
        output[name]=dict(four=L,three=K,count=len(D),bulk=str(sub))
        print(name,len(D),L,K,round(time.time()-start,2),flush=True)
        (results/'v20rvjet_pall.json').write_text(json.dumps(output,indent=1)+'\n',encoding='utf8')
    print('total',sum(v['three'][1]for v in output.values()),flush=True)
if __name__=='__main__':run()

