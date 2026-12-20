"""Check hard rays without integrating any simplex variables.
A common denominator removes all b-dependent non-polynomial factors."""
from v20rfguard import guard
if __name__=='__main__':guard(850)
from v20backm4_sum import *
from flint import fmpq_mpoly_ctx as Ctx

def leading(row,rows):
    i,r,j,c,p,E,N,edge,g=row
    assert c<0 and g==0
    R0=Ctx.get(('q','a','D','b')+tuple('z'+str(l)for l in range(len(N))))
    q,a,d,b0,*z=R0.gens();H=sum(z)
    L={9:1,11:1,12:a,14:a,13:1+a,15:1+a}
    F=sum(z[i]*z[j]*L[s^t]for i,s in enumerate(N)for j,t in enumerate(N)if i<j and s^t in L)
    h0=min([2*A-sum(v)for _,_,A,_,v in rows]or[0])
    A0=min([A for _,_,A,_,v in rows]or[0])
    A1=max([A for _,_,A,_,v in rows]or[0])
    grouped=defaultdict(Counter)
    for (col,k,A,m,v),w in rows.items():
        assert not k
        for t,x in enumerate(w.coeffs()):
            if x:grouped[col,A,2*A-sum(v)][(m[1],m[3]+m[5],m[4],t)+v]+=x
    f=defaultdict(lambda:R0.constant(0))
    for (col,A,h),P in grouped.items():
        U=R0.from_dict(dict(P))
        f[col]+=U*H**(h-h0)*F**(A1-A)*prod(t-b0 for t in range(A0,A))
    return {k:v for k,v in f.items()if v}

def test():
    rows=json.loads(filename('B.json').read_text(encoding='utf8'))
    out=[]
    for row,z in rows:
        i,r,j,c,p,E,N,edge,g=row
        u=next(u for h,u in read(i)if h[1]==r)
        X=leading(row,u)
        assert sorted(X)==sorted(c for c,k,t in z),(i,sorted(X))
        if X:
            assert len(N)==3 and parts(tuple(N))==('single',(0,2,'u'))
            out.append([i,r,sorted(X)])
    assert len(rows)==49 and len(out)==10
    return dict(hard=49,zero_at_integrand=39,nonzero=out)

if __name__=='__main__':
    val=test()
    print(val)
    filename('hardproof.json').write_text(json.dumps(val,indent=1)+'\n',encoding='utf8')
