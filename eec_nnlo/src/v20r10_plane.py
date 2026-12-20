"""Closed transverse moments of the hard (1,0) branch."""
from v20r10_source import *
from v20rvjet_rat import b,R,Series,gamma,combine,norm,poch
from math import comb,prod,factorial as fac
from v20r10_loop import output,L,mask
# q=xrD,f=yrE, F=p+q+f, p=xy. Powers over x,y,r,x+y,x+r,y+r.
p=(1,1,0,0,0,0);q=(1,0,1,0,0,0);f=(0,1,1,0,0,0)
R0=(0,0,1,1,0,0);C=(0,1,-1,-1,1,0)
t=(0,1,1,-1,-1,0);om=(1,0,0,-1,-1,0)
nil=(0,)*6
def mul(v,n):return tuple(x*n for x in v)
def add(*args):return tuple(map(sum,zip(*args)))
def sw(v):return v[1],v[0],v[2],v[3],v[5],v[4]
def rev(w):return w&4|(w&1)<<1|(w&2)>>1
def shift(D,x=nil,c=1,flip=False):
    return {(sw(add(y,x))if flip else add(y,x),k,s^flip):v*c for (y,k,s),v in D.items()}
def together(*D):
    T=defaultdict(R)
    for d in D:
        for k,v in d.items():T[k]+=v
    return {k:v for k,v in T.items()if v}
@lru_cache(None)
def Bt(a,d):
    # B_t(a+b,d+b) as rational monomials times t^b (1-t)^b or b B_t(b,b).
    assert a<=0 and d<=0
    if a==d==0:return {(nil,1,0):1/b}
    if a:return together(shift(Bt(a+1,d),nil,(a+d+2*b)/(a+b)),{(add(mul(t,a),mul(om,d)),0,0):1/(a+b)})
    return together(shift(Bt(0,d+1),nil,(d+2*b)/(d+b)),{(mul(om,d),0,0):-1/(d+b)})
@lru_cache(None)
def mom(q0,f0,k):
    # k>0, q0,f0>=0. Translate U by y/(x+y), then radial moments.
    out=defaultdict(R)
    for i in range(q0+1):
        for j in range(f0+1):
            if (i+j)%2:continue
            d=(i+j)//2
            angle=comb(q0,i)*comb(f0,j)*2**(i+j)*(-1)**j
            angle*=prod(((2*a+1)/(2+2*a+2*b)for a in range(d)),start=R(1))
            for m in range(q0-i+1):
                for n in range(f0-j+1):
                    # m,n powers of U'^2 from the even square terms.
                    g=d+n+m
                    X=2*(f0-n)-j;Y=2*(q0-m)-i
                    J=add((X,Y,0,-X-Y,0,0),mul(q,q0),mul(f,f0),
                          mul((1,1,0,-1,0,0),1+g-k),mul(R0,-1-g))
                    out[J,0,0]+=angle*comb(q0-i,m)*comb(f0-j,n)*poch(1+g,1)*poch(k-1-g,-1)/fac(k-1)
    return {key:v for key,v in out.items()if v}
@lru_cache(None)
def plane(i,j,k):
    """Integrate q^i f^j F^-k. Return power, component, swap, rational.
    0=J^b t^b(1-t)^b, 1=J^b b B_t(b,b), 2=1. J=((x+r)/r)^2.
    Gamma(1-b) for 0/1; Gamma(1-b)*Gamma(1+b)^2/Gamma(1+2b) for 2.
    """
    if k<0:return together(shift(plane(i,j,k+1),p),plane(i+1,j,k+1),plane(i,j+1,k+1))
    if not k:
        if max(i,j)>=0:return {}
        v=poch(1+i,1)*poch(1+j,1)*poch(-1-i-j,-1)/poch(2+i+j,2)
        return {(add(mul(q,i),mul(f,j)),2,0):v/(fac(-i-1)*fac(-j-1))}
    if max(i,j)<0:
        return shift(together(plane(i,j,k-1),shift(plane(i+1,j,k),nil,-1),shift(plane(i,j+1,k),nil,-1)),mul(p,-1))
    if min(i,j)>=0:return mom(i,j,k)
    if j<0:return shift(plane(j,i,k),flip=True)
    if j>0:
        return together(plane(i,j-1,k-1),shift(plane(i,j-1,k),p,-1),shift(plane(i+1,j-1,k),nil,-1))
    m=-i
    v=poch(m+k-1,-1)/(fac(m-1)*fac(k-1))
    J=add(mul(q,i),mul(R0,-k),mul(C,1-m-k))
    return together(*(shift(Bt(1-m+l,2-m-k),add(J,mul(t,m-1-l)),v*comb(m-1,l)*(-1)**l)for l in range(m)))
def series(v):
    v=v*b
    assert v.val()>=0
    j=next(i for i,w in enumerate(v.v.coeffs())if w)
    return Series(v.u.coeffs()[j:],prec=L)/Series(v.v.coeffs()[j:],prec=L)
@lru_cache(None)
def reduce(i,j,k):
    return [(a,l,s,series(v))for (a,l,s),v in plane(i,j,k).items()]
def angle(rec):
    T=defaultdict(lambda:[Q(0)]*L)
    for c,n,w,h,i,j,k,*tail in rec['rows']:
        X,Y,Z,A,C,H,a,num,den=tail
        T[c,n,w,i,j,k,(X+h+2,Y+h+2,Z+1,A,C,H)][a]+=Q(num,den)
    out={}
    for (c,n,w,i,j,k,x),v in T.items():
        r=Series(v,prec=L)
        if not r.length():continue
        for d,t,s,y in reduce(i,j,k):
            z=sw(add(x,d))if s else add(x,d)
            key=(c,n,rev(w)if s else w,t,z)
            if key in out:out[key]+=r*y
            else:out[key]=r*y
    return {k:v for k,v in out.items()if v.length()}
def file(a,z):return results/'v20r10_plane'/f'{a:03}-{z:03}.json.gz'
def bundles(size=10):
    for a in range(0,425,size):yield a,min(a+size,425)
def merge(T,D):
    for k,v in D.items():
        if k in T:T[k]+=v
        else:T[k]=v
def produce():
    start=time.perf_counter()
    for a,z in bundles():
        if file(a,z).exists():continue
        T={};nr=0
        for i in range(a,z):
            rec=read(output(i));nr+=len(rec['rows'])
            merge(T,angle(rec))
        rows=[[*k,[str(q)for q in v.coeffs()]]for k,v in T.items()if v.length()]
        print(a,z,nr,len(rows),round(time.perf_counter()-start,2),flush=True)
        write(file(a,z),dict(lo=a,hi=z,rows=rows))
def collect():
    D={}
    for a,z in bundles():
        merge(D,{(c,n,w,j,tuple(t)):Series([Q(x)for x in y],prec=L)for c,n,w,j,t,y in read(file(a,z))['rows']})
    return {k:v for k,v in D.items()if v.length()}
if __name__=='__main__':produce()


