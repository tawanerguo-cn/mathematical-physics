"""Beta moments on residual tori of RR normal cones at alpha=2."""
from v20backbeta import *
from v20backjet import P1,Q,Ctx,fmpz_mat
from v20backweight import *
from flint import fmpq_mat
import math

# All basis factors use FLINT's monic-in-content convention. Strip Laurent monomials.
@lru_cache(512)
def decomp(txt,n):
    R=Ctx.get(tuple('t'+str(i)for i in range(n)))
    # Polynomials reconstructed from canonical sparse keys.
    return R.from_dict({m:Q(p,q)for m,p,q in txt}).factor()
def factor_prim(A):
    c,fs=A.factor()
    powers=[0]*A.context().nvars()
    h={}
    for f,j in fs:
        if len(f)==1:
            m,a=next(f.terms())
            assert a==1
            powers=[x+j*int(y)for x,y in zip(powers,m)]
        else:h[str(f)]=(f,int(j))
    return c,powers,h
def primitives(P):
    rates=[0]*P[0].context().nvars()
    factors={};q=Counter()
    for a,r in zip(P,P1):
        c,mon,h=factor_prim(a)
        assert c==1,(a,c)
        rates=[x+r*y for x,y in zip(rates,mon)]
        for k,(p,v) in h.items():factors[k]=p;q[k]+=v*r
    keys=tuple(sorted(factors))
    return keys,[factors[k]for k in keys],rates+[q[k]for k in keys]
def slopes(x,P,V,S,seed=101):
    r=x['r'];d=x['d'];cols=x['cols']
    g=projection(V[r],S[r],2,d,seed)
    h=[int(i<3)+g[i]for i in cols]
    k,p,t=primitives(P)
    u=[v+(h[j] if j<len(h)else Q(0))for j,v in enumerate(t)]
    return k,p,u
def matrix(w,p):
    """For each beta, return rows A,B,A+B together with their gamma signs."""
    A=[];sign=[]
    for a,b in p:
        for x,t in ((a,1),(b,1),(plus(a,b),-1)):
            q=[w*j for j in x]
            assert all(int(j)==j for j in q)
            A.append(tokey(q));sign.append(t)
    return np.array(A,dtype=np.int64),tuple(sign)
def product(a,b):return sum((x*y for x,y in zip(a,b)),Q(0))
def datarows(x,R,keys,shift,X,width):
    for c,j,f,den in x['rows']:
        v=readpoly(R,den)
        a,columns,extra=factor_prim(v)
        assert not set(extra)-set(keys),(v,extra.keys(),keys)
        p0=np.array([-m for m in columns]+[-extra[k][1]if k in extra else 0 for k in keys],np.int64)
        h=np.array([m for m,p,q in f],np.int64)
        N=X[:,:len(columns)]@h.T+(X@p0)[:,None]
        if width!=1:
            assert not np.any(N%width),(x['i'],x['r'],width,N[:,np.any(N%width,axis=0)][:,:2])
            N=N//width
        yield c,j,[(u,Q(b,t)/a)for u,(m,b,t)in zip(N.T.tolist(),f)]
@lru_cache(None)
def harm(a):return sum((Q(1,j)for j in range(1,a+1)),Q(0))
@lru_cache(None)
def ints(k,t):
    if k>0:
        return 0,Q(factorial(k-1))**t,harm(k-1)*t
    return -t,Q((-1)**k if k==0 else (-1)**(-k),factorial(-k))**t,harm(-k)*t
def expand_gamma(nums,sgn,slopes,j=0):
    """After removing common product Gamma(1+s b) to signed powers.
    This product is 1+O(b^2). Individual monomials may have higher poles.
    """
    order=j;v=Q(1)
    if j-sum(s for k,s in zip(nums,sgn)if k<=0)>0:return (1,Q(0),Q(0))
    for k,s,u in zip(nums,sgn,slopes):
        e,c,h=ints(k,s)
        order+=e;v*=c
        if e:
            if not u:
                if e==1:return (1,Q(0),Q(0))
                raise ZeroDivisionError((k,s,nums,slopes))
            v=v/u if e<0 else v*u
    if order>0:return (1,Q(0),Q(0))
    if order==0:return (0,v,Q(0))
    a=sum((ints(k,t)[2]*q for k,t,q in zip(nums,sgn,slopes)),Q(0))
    return order,v,v*a
def deep(nums,sgn,slopes,j,weight):
    kmax=sum(s for k,s in zip(nums,sgn)if k<=0)-j
    if kmax<0:return {}
    d=[weight]+[Q(0)]*kmax
    for k,t,u in zip(nums,sgn,slopes):
        if k>0:it=range(1,k);sign=t
        else:it=range(k,1);sign=-t
        for k0 in it:
            if k0==0:
                if not u:
                    if sign>0:return {}
                    raise ZeroDivisionError((k,t,nums))
                d=[x*u if sign>0 else x/u for x in d]
            elif sign>0:
                for m in range(kmax,0,-1):d[m]=k0*d[m]+u*d[m-1]
                d[0]*=k0
            else:
                d[0]/=k0
                for m in range(1,kmax+1):d[m]=(d[m]-u*d[m-1])/k0
    return {n-kmax:t for n,t in enumerate(d)}
def pack(x,V,S,seeds=(101,211),compute=True):
    R,P=init(x)
    k,p,t=slopes(x,P,V,S,seeds[0])
    ch=beta_chain(p)
    if ch is None:ch=beta_chain(p,nmax=2)
    if ch is None:return None
    w,C=ch;X,sgn=matrix(w,C)
    out=[];info=Counter()
    for seed in seeds:
        k,p,t=slopes(x,P,V,S,seed)
        B=[product(row,t)/w for row in X.tolist()]
        assert sum(u*v for u,v in zip(B,sgn))==0
        out.append([B,defaultdict(Q)])
    for c,j,rows in datarows(x,R,k,t,X,w):
        for nums,weight0 in rows:
            pole=sum(t for t,k in zip(sgn,nums)if k<=0)-j
            info[pole]+=1
            if not compute or pole<0:continue
            for B,d in out:
                if pole<=1:
                    order,v,lin=expand_gamma(nums,sgn,B,j)
                    if v:d[c,order]+=v*weight0
                    if lin:d[c,order+1]+=lin*weight0
                else:
                    for o,v in deep(nums,sgn,B,j,weight0).items():d[c,o]+=v
    vals=[]
    for B,d in out:
        assert not any(q and p<-1 for (c,p),q in d.items()),(x['i'],x['r'],B,d)
        # Gamma(1+b*s) factors contribute only at order b^2 or higher.
        vals.append({(c,p):q/w for (c,p),q in d.items()if q})
    return info,vals
def measure(d,rg=None,seeds=(101,211),compute=True):
    fam=list(geometries('mellin','RR'));a=degrees("RR")
    nt=Counter();orders=Counter();t0=time.perf_counter();lines=[];miss=[]
    subset=answers(d,rg if d==5 else None)
    for i,x in enumerate(subset):
        q=x['i'];V=np.array(fam[q][-1]);S=np.array(a[q][1])
        if d==6 and rg and not any(l<=q<r for l,r in rg):continue
        try:u=pack(x,V,S,seeds,compute)
        except Exception:
            print('failed',i,q,x['r'],flush=True);raise
        if u is None:
            miss.append([q,x['r']]);continue
        count,rows=u
        orders.update(count)
        nt['hits']+=1
        for j,v in enumerate(rows):
            nt[j,0]+=int(any(p==0 and a for (c,p),a in v.items()))
            nt[j,-1]+=int(any(p==-1 and a for (c,p),a in v.items()))
        lines.append([q,x['r'],x['cols'],[[[c,l,str(t)]for(c,l),t in sorted(v.items())]for v in rows]])
        if i%100==99:print(i+1,nt,orders,len(miss),time.perf_counter()-t0,flush=True)
    print('end',nt,orders,len(miss),time.perf_counter()-t0,flush=True)
    return dict(d=d,range=rg,seeds=seeds,missing=miss,rows=lines)
if __name__=='__main__':
    from v20rfseven_guard import install
    install(950)
    d=int(sys.argv[1]);rg=None if len(sys.argv)<4 else [tuple(map(int,sys.argv[2:4]))]
    ans=measure(d,rg)
    dest='v20backgamma_'+str(d)+(''if not rg else '_%s_%s'%rg[0])+'.json'
    (results/dest).write_text(json.dumps(ans,separators=(',',':'))+'\n',encoding='utf8')
