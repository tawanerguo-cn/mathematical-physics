from v19rv_integral import *
from v4loop import Sector,zero,poch,C as ring
@lru_cache(None)
def prodm(e,h):
    return prod(math.factorial(h+k-1)//math.factorial(h-1) if k>=0 else F(math.factorial(h+k-1),math.factorial(h-1))for k in e)*F(math.factorial(3*h-1),math.factorial(3*h+sum(e)-1))
def direct(h):
    # original D-dimensional loop projection without using reduced table
    Q=defaultdict(F);groups=defaultdict(list)
    count=0;n=0
    for src,i,col,e,M,tt,G in valid():
        count+=1;n+=len(tt)
        a=next(iter(G[0]))
        groups[tuple(M)].append((src,col,e,tt,a))
    for M,rows in groups.items():
        sec=Sector(M,2*h+2,None)
        for src,col,e,tt,a in rows:
            u=defaultdict(lambda:defaultdict(F))
            for t in tt:
                w,d,T,E=unpack(t);u[E][T]+=w*(2*h+2)**d
            X=sum((ring.from_dict(P)*sec.moment(E)for E,P in u.items()),zero)
            L=[i for i,v in enumerate(edges)if a not in v]
            w=F(0)
            for m,v in X.terms():
                assert sum(m[i]for i,p in enumerate(edges)if a in p)==1
                j=next(x+y-a for i,(x,y)in enumerate(edges)if a in (x,y)and m[i])
                p=[int(m[i])-e.count(sum(1<<j for j in edges[i]))for i in L]
                for t,i in enumerate(L):
                    if j in edges[i]:w+=v*prodm(tuple(b+(k==t) for k,b in enumerate(p)),h)/2
            Q[col,len(M)]+=w*(F(-1,512)if src=='RVg'else F(1))
    print(count,n,Q,flush=True)
    return Q
def run():
    mp.dps=60;ctx.prec=310
    h=4
    x=direct(h)
    b=C('3.000000000000000000000000000001')
    y=defaultdict(lambda:C(0))
    for (c,k),v in sums(b+1,168,table2()).items():y[c,1+len(k)]+=v*(-b).rgamma()
    from v15kernel import val
    assert set(x)-set(y)=={('FFf',4)} and not x['FFf',4] and not (set(y)-set(x))
    errs={str(k):abs(asmp(y[k])-val(v))/(1+abs(val(v)))for k,v in x.items()}
    print(errs,flush=True)
    (root/'results/v19rv_exact.json').write_text(json.dumps(dict(h=h,reference={str(k):str(v)for k,v in x.items()},scaled=errs),default=str,indent=1)+'\n')
if __name__=='__main__':run()
