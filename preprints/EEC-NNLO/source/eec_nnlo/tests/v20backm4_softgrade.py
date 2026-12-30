"""Pointwise order before integration of the opposite-collinear spectator regions."""
from v20rfguard import guard
if __name__=='__main__':guard(850)
from v20backm4_sum import *
from flint import fmpq_mpoly_ctx as Ctx

def order(row,rows):
    i,r,j,c,p,E,N,edge,g=row
    assert c>=0
    mask=tuple(q^N[c]for k,q in enumerate(N)if k!=c)
    cn=Ctx.get(('a','p','D','K','b')+tuple('z'+str(l)for l in range(len(mask))))
    a,p,d,k0,b0,*z=cn.gens()
    zero=cn.constant(0);one=cn.constant(1)
    m=-g
    def mul(x,y):
        v=tuple(sum((x[i]*y[k-i]for i in range(k+1)),zero)for k in range(m+1))
        return v
    def val(*xs):return (xs+(zero,)*(m+1))[:m+1]
    L={1:one,4:a,5:1+a,2:one,8:p,10:1+p}
    H=val(one,sum(z))
    F=[zero,zero,zero]
    for s,h in zip(mask,z):
        if s==5:F[0]+=h
        if s==10:F[0]+=d*h
        for t,u in zip(mask,z):
            if not(s&5 and t&10):continue
            F[0]+=L[s]*L[t]*h*u
            if s==5:F[1]+=h*u
            if t==10:F[1]+=h*u*d
            if s&4 and t&8:F[1]+=h*u*k0;F[2]+=h*u*d
    # Scale by F^A1 H^-h0/Gamma(A0-b) after extracting the valuation.
    h0=min([2*A-sum(v)for _,_,A,_,v in rows]or[0])
    A0=min([A for _,_,A,_,v in rows]or[0])
    A1=max([A for _,_,A,_,v in rows]or[0])
    tables=H,val(*F),val(a*p,k0,d)
    @cache
    def power(i,k):
        if not k:return val(one)
        return mul(power(i,k-1),tables[i])
    @cache
    def suffix(A,h,t):
        s=mul(power(0,h-h0),mul(power(1,A1-A),power(2,t)))
        return tuple(k*prod(x-b0 for x in range(A0,A))for k in s)
    grouped=defaultdict(Counter)
    for (col,k,A,S,v),w in rows.items():
        u=v[:c]+v[c+1:]
        for t,x in enumerate(w.coeffs()):
            if x:grouped[col,k,A,2*A-sum(v),S[5]][(S[3],S[2],S[4],0,t)+u]+=x
    f=defaultdict(lambda:zero)
    for (col,k,A,h,t),P in grouped.items():
        U=cn.from_dict(dict(P))
        if U:
            for n,v in enumerate(suffix(A,h,t)[:1-k]):
                if v:f[col,n+k]+=U*v
    suffix.cache_clear();power.cache_clear()
    return min((n for (c,n),v in f.items()if v),default=1)

def main():
    rays=assemble()
    profiles=Counter();detail=[]
    t=time.monotonic()
    for i in sorted(set(i for (i,r),(v,z)in rays.items()if v[3]>=0)):
        for row,rows in read(i):
            if row[3]<0:continue
            z=rays[i,row[1]][1]
            k=order(row,rows)
            low=min((n for c,n in z),default=1)
            assert row[-1]<=k<=low,(row,k,low)
            profiles[row[-1],k,low]+=1
            detail.append([i,row[1],row[-1],k,low])
        if len(detail)%30==0:print(i,len(detail),profiles,round(time.monotonic()-t,1),flush=True)
    out=dict(profiles=sorted([*a,v]for a,v in profiles.items()),axes=detail)
    filename('softgrade.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
    print(profiles)
if __name__=='__main__':main()
