"""Independent cubature of the angularly reduced integrand. No simplex IBP or MZV input."""
import numpy as np
from scipy.special import gamma
from itertools import permutations
from collections import defaultdict
from time import perf_counter
from math import prod
import json
from v20jetind import angular,read,colors,results

def weights(p,a,w):
    # Integrals of the Lagrange polynomials via shifted Legendre moments.
    H=np.ones(len(a),complex)/p
    for j in range(1,len(a)):H[j]=H[j-1]*(p-j)/(p+j)
    return w*(((2*np.arange(len(a))+1)*H)@a)

def hyper(b,x,n=105):
    c=np.empty(n,complex);c[0]=1
    for k in range(1,n):c[k]=c[k-1]*(b+k-1)*(k-b)/((b+k)*k)
    return np.polynomial.polynomial.polyval(x,c)*(1-x)**(-b)

def prepare(T):
    rows=[];seen={};groups=set()
    for (o,idx,i,M),v in T.items():
        P=M[:-1]
        mon=tuple(sorted((x,r)for x,r in zip([1,2,4,7,6,8,11,9 if o else 10,3],P+(1-sum(P),)) if r))
        if mon not in seen:seen[mon]=len(seen)
        key=i+int(o)
        assert (not o)or i==3
        # kernels 0=PP,1=PGy,2=GyP,3=GyGy,4=GyGx
        groups.add(idx)
        rows.append((seen[mon],key,idx,[float(w)for w in v.coeffs()]))
    return list(seen),rows,sorted(groups)

def sector(perm,n,data,bs):
    allm,rows,idx=data
    a,w=np.polynomial.legendre.leggauss(n)
    V=np.polynomial.legendre.legvander(a,n-1).T
    a=(a+1)/2;w=w/2
    R,S,T=np.meshgrid(a,a,a,indexing='ij')
    xyz=(R.ravel(),S.ravel(),T.ravel())
    base=np.ones_like(xyz[0])
    X=[base]
    for x in xyz:X.append(X[-1]*x)
    X=np.array([X[perm.index(i)] for i in range(4)])
    raw={mask:sum(X[i]for i in range(4) if mask>>i&1)for mask in range(1,16)}
    lead={mask:min(perm.index(i)for i in range(4)if mask>>i&1)for mask in raw}
    powers=np.array([[3-i+sum(r for m,r in u if lead[m]>i)for i in range(3)]for u in allm])
    low=powers.min(axis=0)
    z=raw[15]
    common=1/z**5
    for j,x in enumerate(xyz):common=common*x**(2-j-low[j]+1)
    table=np.empty((len(allm),len(z)))
    cache={}
    for k,u in enumerate(allm):
        v=common
        for m,r in u:
            if (m,r)not in cache:cache[m,r]=raw[m]**r
            v=v*cache[m,r]
        table[k]=v
    # PP, PG, GP, GG. For a distance whose pole is the smallest fraction,
    # use the exact complementary beta connection to avoid nonanalytic tails.
    orient={}
    for g in (6,10,9):
        i=g&3;j=g^i;other=3^i
        flag=lead[i]>max(lead[other],lead[j])
        x=raw[i]*raw[3|j] if flag else raw[other]*raw[j]
        y=x/(raw[3]*raw[g])
        assert np.max(y)<.750001
        orient[g]=(flag,y)
    def slopes(k):
        T={1:2,2:2}
        for j,c in [(4,k[0]),(8,k[1])]:
            if c:T[c]=T.get(c,0)+2
            else:
                for m,d in [(1,1),(2,1),(j,1),(3|j,1),(3,-2)]:T[m]=T.get(m,0)+d
        E=np.array([sum(p for m,p in T.items()if lead[m]>i)for i in range(3)])
        C=sum(p*np.log(raw[m])for m,p in T.items())-8*np.log(z)
        for j in range(3):C=C-E[j]*np.log(xyz[j])
        return E,C
    columns={0:[(0,0)],1:[(0,10)],2:[(6,0)],3:[(6,10)],4:[(6,9)]}
    slopes0={}
    ans=[]
    for b in bs:
        wgt={}
        def measure(k):
            if k not in wgt:
                if k not in slopes0:slopes0[k]=slopes(k)
                slope,ex=slopes0[k]
                p=low+b*slope
                assert np.min(abs(p))>1e-5
                W=[weights(u,V,w)for u in p]
                wgt[k]=(W[0][:,None,None]*W[1][None,:,None]*W[2][None,None,:]).ravel()*np.exp(b*ex)
            return wgt[k]
        terms={0:[(0,1)]}
        for g,(flag,y)in orient.items():
            h=hyper(b,y)
            terms[g]=[(0,h)]if not flag else [(g,b*gamma(b)**2/gamma(2*b)),(0,-h)]
        phi=[]
        for key in range(5):
            [(i,j)]=columns[key]
            phi.append(sum(measure((m,r))*x*y for m,x in terms[i] for r,y in terms[j]))
        phi=np.array(phi)
        pp=table@phi.real.T+1j*(table@phi.imag.T)
        y=defaultdict(complex)
        for i,j,k,v in rows:y[k]+=pp[i,j]*sum(t*b**l for l,t in enumerate(v))
        pref=8*np.exp(-3*np.euler_gamma*b)*gamma(1-b)**2/((1+b)*b**2*gamma(1+b))
        ans.append([y[k]*pref for k in idx])
    return np.array(ans)

def check(n,m=24,r=.032):
    data=prepare(angular(read()))
    bs=r*np.exp(2j*np.pi*np.arange(m//2+1)/m)
    v=sum(sector(p,n,data,bs) for p in permutations(range(4)))
    v[1:-1]*=2
    a=np.array([((bs[:,None]**(5-k))*v).sum(0).real/m for k in range(7)]).T
    ref=json.loads((results/'v20jetind.json').read_text(encoding='utf8'))
    refs={(tuple(J),name):np.array(list(map(float,L)))for J,name,p,L in ref['terms']}
    out=[]
    for (J,c),V in zip(data[2],a):
        Y=refs[J,colors[c]]
        err=abs(V-Y)/(1+abs(Y))
        out.append(dict(J=J,c=colors[c],scaled=err.tolist(),values=V.tolist()))
    return dict(n=n,m=m,r=r,rows=out,maximum=max(max(x['scaled'])for x in out))

def fixed(h,t,R,S,n):
    # Direct Feynman-parameter angular tensor quadrature. Only radial powers
    # are continued; the angular reductions and IBP tables are not used.
    from scipy.special import roots_jacobi,beta,betainc
    from functools import lru_cache
    from v20jetind import expand
    b=h-1;y=1-t
    s,w=roots_jacobi(n,0,h-2)
    s=(s+1)/2;w*=2**(1-h)
    @lru_cache(None)
    def integrate(r,d,e):
        mu=t*y*(1+r)/r
        f=gamma(h)/r
        if d>=0 and e>=0:
            v=f*gamma(1-h)*mu**b
            k=f*h*gamma(-h)*mu**h
            U=y*v;M=y*y*v+k
        else:
            assert min(d,e)==-1 and max(d,e)>=0
            a=y if d<0 else t
            c=mu+a*a*(1-s)
            pos=s*a if d<0 else 1-s*a
            z=w*c**(h-2)*gamma(2-h)*f
            v=sum(z);U=sum(z*pos)
            M=sum(z*pos**2+w*c**(h-1)*s*h*gamma(1-h)*f)
        if d==1:return M,0,0
        if e==1:return M-2*U+v,0,0
        return v,U,M
    def H(r,type_):
        if type_==0:return (t*y*r*(1+r))**b
        A=y if type_==1 else t
        w=(1-A)*r/(A+r)
        return (A+r)**(2*b)*b*beta(b,b)*betainc(b,b,w)
    rows=[]
    for J,P in read().items():
        for col,k,X,D,num,den in P:
            a,d,c,f,m=D
            z,u,l=integrate(R,a,c);v,g,h2=integrate(S,d,f)
            ang=(l*v+z*h2-2*u*g) if m else z*v
            h0=t**(X[0]+2)*y**(X[1]+2)*R**(X[2]+1)*S**(X[3]+1)
            raw=ang*h0*(R*S)**(2*b)/(gamma(b)*gamma(1-b))**2/(1+R)**J.count(7)/(1+S)**J.count(11)
            out=0.
            for (op,i,L),a0 in expand(J,tuple(X),tuple(D)).items():
                coeff=prod(u**j for u,j in zip([t,y,R,1+R,y+R,S,1+S,(t if op else y)+S],L))
                out+=coeff*H(R,i//2)*H(S,-1 if op else i%2)*float(a0)
            rows.append((J,col,b**k*num/den,raw,out))
    return rows

def angular_check(h,t,R,S,n):
    # The angular table is folded by interchanging detectors on selected terms.
    ref=defaultdict(float);vals=defaultdict(float);errors=[]
    for (J,c,w,u,v),(_,_,_,x,y)in zip(fixed(h,t,R,S,n),fixed(h,1-t,R,S,n)):
        ref[J,c]+=w*(u+x);vals[J,c]+=w*(v+y)
        errors.append(abs(u+x-v-y)/(1+abs(v+y)))
    return dict(h=h,t=t,R=R,S=S,order=n,records=len(errors),max_scaled=float(max(errors)),group_rel=float(max(abs(ref[key]/v-1)for key,v in vals.items()if v)))

def run():
    t=perf_counter();outs=[]
    for n in (12,20,28):
        u=check(n,m=28,r=.036)
        print(n,u['maximum'],perf_counter()-t,flush=True)
        outs.append(u)
    (results/'v20jetind_check.json').write_text(json.dumps(outs,indent=1)+'\n',encoding='utf8')
    run_angular()

def run_angular():
    tests=[angular_check(*args,n)for args in [(1.31,.36,.83,1.17),(1.47,.79,2.1,.26)]for n in [12,24,40]]
    print(tests,flush=True)
    (results/'v20jetind_angles.json').write_text(json.dumps(tests,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

