"""Tensor, contiguous relation and direct b=1/3 control cases."""
from collections import Counter,defaultdict
from math import factorial,prod,comb
from functools import lru_cache
from mpmath import mp
from flint import acb as C,ctx,fmpq as Q
import json
from v20rfsquare import Reduce,geometry,tensor,ISET,base_rows,groups,results,edge
from v20jetsquare import tensor as oldtensor,geometry as oldgeometry
from v20jetsquare_third import Y,moments,B
from v20jetsquare_numeric import functions,factor

def baseline():
    by=Counter();pairs=set()
    # All seeds occur at j=2,3. Ensure the closure conditions used for arbitrary N.
    for j,I,J,T in base_rows():
        if I not in ISET:continue
        assert j in (2,3)
        for c,b,X,D,p,q in T:
            a=geometry(I,J,X,D)
            tag,A,M,k=a
            t=tensor(I[0],M,k)
            by[j]+=1
            assert k[0]>=j-3
            if j==3:
                assert a==oldgeometry(I,J,X,D)
                if (I[0],M,k)not in pairs:
                    assert t==oldtensor(I[0],M,k)
                    pairs.add((I[0],M,k))
    return dict(seeds=by,old_tensors=len(pairs))

def compare_gauss():
    b=Q(2,17)
    R=Reduce(point=b)
    w=mp.mpf(str(b));h=1+w
    worst=0;count=0
    for t in (mp.mpf('0.17'),mp.mpf('0.61')):
        F=mp.hyp2f1(-3*w,3*w,h,t)
        Z=-9*w*t/h*mp.hyp2f1(1-3*w,1+3*w,h+1,t)
        for p in range(7):
            for q in range(-5,4):
                y=mp.fsum(mp.mpf(str(r))*t**j*(1-t)**l*(Z if k else F)
                          for j,l,k,r in R.signed_gauss(p,q))
                z=w*B(h+3*w+p,h-3*w+q)/B(h+3*w,h-3*w)*mp.hyp2f1(-3*w-p,3*w-q,h,t)
                worst=max(worst,abs(y-z)/(1+abs(z)));count+=1
    assert worst<mp.mpf('1e-50')
    return dict(gauss_cases=count,scaled_worst=str(worst))

@lru_cache(None)
def L(kind,n,alpha,beta,A,t):
    a=alpha+3;d=beta+mp.mpf(5)/3
    c=t+mp.mpf(4)/3;k=A+t+(1 if kind==7 else 2)
    e=k-c;g=a+d-c
    coeff=mp.gamma(e)*mp.gamma(d)/mp.gamma(g)
    if a>=k:
        def poly(i):return (1 if n==1 else i+1)*mp.rf(i+k,a-k)
        val=mp.zero
        for j in range(a-k+n):
            diff=sum((-1)**(j-i)*comb(j,i)*poly(i)for i in range(j+1))
            val+=diff*B(c+j,g-j-1)
        return coeff*val
    # Polynomial division plus simple roots of 1/[(m+a)...(m+k-1)].
    val=B(c,g-1) if n==2 and k==a+1 else mp.zero
    for j in range(a,k):
        A=mp.mpf(1 if n==1 else 1-j)*(-1)**(j-a)/(factorial(j-a)*factorial(k-1-j))
        term=B(c-j,g)*(mp.digamma(c-j+g)-mp.digamma(g))
        term-=mp.fsum(B(c-j+i,g)/i for i in range(1,j))
        val+=A*term
    return coeff*val

def reference(I,J,T):
    kind=I[0]
    raw=defaultdict(Q)
    for c,j,X,D,p,q in T:
        tag,A,M,k=geometry(I,J,X,D)
        v=Q(p,q)*Q(1,3)**j
        for (P,U,t,r,x,y,w,z,l),weight in tensor(kind,M,k).items():
            den=prod(Q(8,3)+2*j for j in range(l))
            raw[tag,P,U,t,A[0]+r,A[1]+x,A[2]+y,w,z]+=v*weight/den
    ans=mp.zero
    for (tag,p,q,t,r,x,y,w,z),v in raw.items():
        if not v:continue
        temp=mp.zero
        for j,m in moments(kind,p,q):
            if kind==13:temp+=m*L(*tag,t+j)*Y(kind,r,x,y,w,z)
            else:temp+=m*L(*tag,t)*Y(kind,r+j,x+j,y,w+p+1-j,z+q+1-j)
        ans+=temp*mp.mpf(str(v))
    h=mp.mpf(4)/3
    return 8*mp.exp(-mp.euler)*ans/(h*mp.gamma(h)*mp.gamma(2*h))

def direct():
    # Weight individual terms by one. Cover each I,J including repeated J, all outer ranks.
    b=Q(1,3)+Q(1,10**18)
    R=Reduce(point=b);F=functions(C(b),250)
    data=[]
    for i,I,J,T in groups(1):
        seen=set()
        for c,j,X,D,p,q in T:
            _,_,M,k=geometry(I,J,X,D)
            rank=sum(k) if I[0]==7 else sum(k[1:])+sum(M[1:])
            s=(rank,0 if I[0]==7 else min(0,k[0]))
            if s in seen:continue
            seen.add(s)
            row=[[c,0,X,D,1,1]]
            ref=reference(I,J,row)
            P=R.integrate(I,J,row)
            v=C(0)
            for (a,h,l),t in P.items():v+=C(t)*F[I[0]][a,0]*(F[0][h][l,0]if I[0]==7 else 1)
            v=v*factor(I[0],C(b))/C(b)
            val=mp.mpf(v.real.mid().str(52,radius=False))
            err=abs(val-ref)/(1+abs(ref))
            data.append(dict(i=i,X=X,D=D,rank=rank,negative_q=s[1],direct=str(ref),nearby=str(val),error=float(err)))
        print('direct',i,len(seen),max(e['error']for e in data),flush=True)
    return data

def run():
    ctx.prec=340;mp.dps=72
    out=dict(baseline=baseline(),gauss=compare_gauss(),direct=direct())
    (results/'v20rfsquare_N1_control.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(out['baseline'],out['gauss'],len(out['direct']),flush=True)
    assert max(e['error']for e in out['direct'])<1e-12
if __name__=='__main__':run()

