"""Enumerate two-grade Euler directions by the dual matroid of all monomial differences."""
from v20rfseven_guard import install
if __name__=='__main__':install(900)
from v20backm67 import *
from v20backbeta import fuse,tokey,scale,axpy,plus
from flint import fmpz_mat,fmpq_mat
from functools import reduce
def possible(tabs,d):
    diffs=[[[x-y for x,y in zip(m,tab[0][0])]for m,_ in tab[1:]]for tab in tabs]
    for i,L in enumerate(diffs):
        if not L:continue
        W=[v for j,z in enumerate(diffs)if i!=j for v in z];n=len(W)
        W.extend(L)
        r,den,rank=fmpz_mat(W).transpose().rref()
        if rank<d:raise ArithmeticError('rank')
        pivots=[next(j for j in range(len(W))if r[t,j])for t in range(d)]
        h=sum(j<n for j in pivots)
        if h==d:continue
        inv=fmpz_mat([W[j]for j in pivots]).inv()
        for bits in product((0,1),repeat=d-h):
            if not any(bits):continue
            row=[sum(inv[j,k]*z for k,z in enumerate(bits,h))for j in range(d)]
            den=max(int(x.q)for x in row)
            assert all(den*x==int(den*x)for x in row)
            q=tuple(int(den*x)for x in row)
            if not all(sum(x*y for x,y in zip(q,w))in(0,den)for w in L):continue
            co=next((z for z in q if z),0)
            if co<0:q=tuple(-z for z in q)
            if not any(abs(k)==1 for k in q):continue
            yield (den,len(L),sum(map(abs,q)),i,q)
def chain(P,terminal=None):
    ring=P[0].context();n=ring.nvars();nu=len(P)+n
    unit=np.identity(nu,dtype=int).tolist()
    start=list(zip(list(ring.gens())+P,map(tuple,unit)))
    seen=set()
    def rec(entries,d):
        if not d:return (1,(),())if all(p==1 for p,v in entries)else None
        A=fuse(entries)
        if A is None:return
        key=tuple(sorted(str(p)for p,v in A))
        if key in seen:return
        seen.add(key)
        tabs=[[(tokey(m),int(c))for m,c in p.terms()]for p,v in A]
        if terminal and terminal(d,A):return 1,(),()
        R=Ctx.get(tuple('z'+str(i)for i in range(d-1)))if d>1 else None
        for width,_,_,piv,q in sorted(possible(tabs,d)):
            j=next(i for i,g in enumerate(q)if abs(g)==1)
            power=(0,)*nu;left=[];special=None
            for i,((p,v),tab)in enumerate(zip(A,tabs)):
                mval=[sum(x*y for x,y in zip(q,m))for m,c in tab]
                m0=min(mval)
                power=axpy(power,v,m0)
                T=[{},{}]
                for deg,(m,c)in zip(mval,tab):
                    k=m[:j]+m[j+1:];T[int(deg!=m0)][k]=c
                if i==piv:special=T,v
                elif d>1:left.append((R.from_dict(T[0]),v))
                elif T[0]!={():1}:break
            else:
                (u,w),v=special
                if width>1:power=scale(power,Q(1,width))
                cot=scale(plus(power,v),-1)
                if not any(power)or not any(cot):continue
                if d>1:
                    left.extend([(R.from_dict(u),scale(cot,-1)),(R.from_dict(w),scale(power,-1))])
                elif u!={():1}or w!={():1}:continue
                ans=rec(left,d-1)
                if ans:return width*ans[0],((power,cot),)+ans[1],(q,)+ans[2]
    return rec(start,n)
def gather():
    L=json.loads((results/'v20backm67_audit.json').read_text(encoding='utf8'))['rows']
    start=time.perf_counter();out=[];counts=Counter()
    for i,j,m,l,r,ts,w in L:
        e,M,V=directions('RV')[i]
        p=base('RV',e,M);pol=initial(p,r)
        t=chain(pol);counts[m,bool(t)]+=1
        if t:
            w,u,c=t;X,sgn=matrix(w,u)
            out.append([i,j,m,l,w,X.tolist(),sgn,c])
        else:print('failed',i,j,flush=True)
        if len(out)%50==0:print(len(out),round(time.perf_counter()-start,2),flush=True)
    print('counts',counts)
    save('_chains',dict(rows=out))
if __name__=='__main__':gather()
