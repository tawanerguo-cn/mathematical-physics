"""Both angular integrations done in the finite GPL algebra."""
from v20sing_bu import *
from fractions import Fraction
def words(idx):
    U=paths[idx]
    def plus(d,key,b):
        add(d,key,b)
    @lru_cache(None)
    def epoint(side,n,W):
        # Coefficient of (u-a)^n at a=q,U in G_q(W;u), keeping actual
        # endpoint GPL symbols. High poles only multiply regular germs here.
        if not n:return {W:Rat(1)}if side or not W else {}
        if not W:return {}
        p=roots[W[0]]
        a=U if side else q
        r=(a-p).reduce()
        assert r,('logarithmic endpoint germ',side,n,W)
        d={}
        for i in range(n):
            for w,f in epoint(side,n-1-i,W[1:]).items():
                plus(d,w,(f*(-1)**i/n/r**(i+1)).reduce())
        return reduce(d)
    @lru_cache(None)
    def I(p,n,W):
        if p is not None and n==1:return {(p,)+W:Rat(1)}
        d={}
        if p is None:
            c=Rat(1)/(n+1)
            plus(d,W,(c*U**(n+1)).reduce())
            if not W:plus(d,(),(-c*q**(n+1)).reduce())
        else:
            r=roots[p];c=Rat(1)/(1-n)
            for side,a in enumerate((q,U)):
                sig=2*side-1
                P=(a-r).reduce()
                if not P:
                    for w,f in epoint(side,n-1,W).items():
                        plus(d,w,(c*sig*f).reduce())
                elif side or not W:plus(d,W,(sig*c*P**(1-n)).reduce())
        if W:
            h=W[0];b=roots[h]
            def take(H,N,D):
                for w,f in I(H,N,W[1:]).items():plus(d,w,(-c*D*f).reduce())
            if p is None:
                for l in range(n+1):take(None,l,(b**(n-l)).reduce())
                take(h,1,(b**(n+1)).reduce())
            elif p==h:take(p,n,Rat(1))
            else:
                D=(b-r).reduce()
                take(h,1,D**(1-n))
                for l in range(1,n):take(p,l,-D**(l-n))
        return reduce(d)
    out={}
    for k,A in load('bu_parts'+str(idx)).items():
        for p,n,num,den in A:
            b=unpack(num,den)
            for (i,w),m in expand(k).items():
                for word,c in I(p,n,w).items():
                    plus(out,(i,word),(b*m*c).reduce())
    return reduce(out)
def endpoints(idx):
    # Algebraic cancellation of negative powers at both Gram roots.
    for side in (0,1):
        pole=('q','1')[side]
        Q0=roots[pole]
        @lru_cache(None)
        def coeff(order,F):
            if order==0:
                if side:
                    return base[{'H':'J','J':'H','R':'S','S':'R'}.get(F,F)]
                return base[F]
            out={}
            for a,K,c in links.get(F,[]):
                if a==pole:
                    for i,b in coeff(order,K).items():add(out,i,(Rat(1)*b*c/order).reduce())
                else:
                    d=(Q0-roots[a]).reduce()
                    for p in range(order):
                        for i,b in coeff(order-1-p,K).items():
                            add(out,i,(Rat(1)*b*c*(-1)**p/order/d**(p+1)).reduce())
            return reduce(out)
        bad={}
        for k,A in load('bu_parts'+str(idx)).items():
            for p,n,num,den in A:
                if p!=pole:continue
                b=unpack(num,den)
                for j0 in range(n):
                    for i,c in coeff(j0,k).items():
                        add(bad,(j0-n,i),(b*c).reduce())
        bad=reduce(bad)
        print('poles',idx,side,sorted(bad),flush=True)
        assert not bad
if __name__=='__main__':
    st=time.perf_counter()
    for idx in range(2):
        endpoints(idx)
        H=words(idx)
        print(idx,len(H),time.perf_counter()-st,flush=True)
        print(sorted(H),flush=True)
        save('bu'+str(idx),[[b,w,*write_term(r)]for (b,w),r in H.items()])
