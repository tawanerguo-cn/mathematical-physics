"""Positive two-level Mellin integrals, allowing width two."""
from v20backexc_beta import *
def beta_steps(entries,d,nu):
    A=fixed_groups(entries)
    tabs=[[(tokey(m),int(c))for m,c in p.terms()]for p,v in A]
    dirs=choices(d,1)
    V=np.array(dirs,dtype=np.int64)
    scales=np.array([np.ptp(V@np.array([m for m,c in tab]).T,axis=1)for tab in tabs]).T
    for ix in np.flatnonzero(np.sum(scales!=0,axis=1)==1):
        piv=int(np.argmax(scales[ix]));q=dirs[ix]
        j=next(i for i,g in enumerate(q)if abs(g)==1)
        target=Ctx.get(tuple('u'+str(i)for i in range(d-1)))
        power=(0,)*nu
        left=[];special=None
        for i,((p,v),tab)in enumerate(zip(A,tabs)):
            val=[sum(x*y for x,y in zip(q,m))for m,c in tab]
            m0=min(val)
            power=axpy(power,v,m0)
            if len(set(val))>2:break
            T=[{},{}]
            for deg,(m,c)in zip(val,tab):
                t=m[:j]+m[j+1:]
                assert t not in T[int(deg!=m0)]
                T[int(deg!=m0)][t]=c
            if i==piv:special=T,v,max(val)-m0
            else:left.append((target.from_dict(T[0]),v))
        else:
            (u,w),v,width=special
            power=scale(power,Q(1,width))
            cot=scale(plus(power,v),-1)
            if not any(power)or not any(cot):continue
            left.append((target.from_dict(u),scale(cot,-1)))
            left.append((target.from_dict(w),scale(power,-1)))
            yield width,(power,cot),fixed_groups(left)
