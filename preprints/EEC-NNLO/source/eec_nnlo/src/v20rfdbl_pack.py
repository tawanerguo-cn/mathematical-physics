"""Packed-integer labels for the higher-dimensional single-triple rays."""
from v20rfdbl_one import *
from v20rfseven_fast import fast
from v20rayaudit import audit
from v20rayform import coefficients,zero
from sympy import expand,sympify,Rational
import gc
CHECK=False

def packed(key,V,show=False):
    c,I,p,J=key
    D,E,order,signed=prepare(key,V)
    slopes=audit(D,E,list(order),False)
    bad=[v for v in slopes if v[1]==0 and v[2]<=0]
    if bad:raise ValueError((key,bad))
    n=len(order)+1
    Z=mzv(n);C=Z.base
    A=vectors(E,n)
    extra={}
    t=monotonic()
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        if show:print('stage',j,len(A),L.n,L.s,round(monotonic()-t,1),flush=True)
        if signed and i==len(order)-1:break
        crossing=(I[0]==11 and J)
        if (crossing or CHECK)and len(L.order)in(3,4)and len(A)>1500:
            from v20rfdbl_projective import compact
            A=compact(A,D,L.order,show)
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        D,C=L.advance(C,Z,drop)
        if (crossing or CHECK)and len(L.order)in(3,4):
            from v20rfsplit import strong
            A=strong(A,L,n+1,1,show)
        else:A=fast(A,L,show)
    if signed:
        h=terminal(A,L,show)
        raw=close(L,C,Z,h,show=show,details=extra)
    else:
        for powers in A:
            assert all(not v or len(f)==1 for v,f in zip(powers,Set(D).keys))
        raw=coefficients(sum(A.values(),zero(n+1,C.nrows())),C,Z,n)
    W=normalise(raw,len(order))
    return dict(color=colors[c],I=I,p=p,J=J,count=len(V),order=order,signed=signed,packed=True,
                ray_count=len(slopes),bad_rays=bad,**extra,b={str(i):str(v)for i,v in W.items()if v})

def run_packed(N,indices=(),show=False,verify=False):
    start=monotonic()
    G=groups(N)
    ratios=proportional(G)
    for i,(key,V)in enumerate(G.items()):
        if indices and i not in indices:continue
        tag='one_'+str(i)
        if not verify and filename(N,tag).exists():continue
        print('start',i,key,len(V),flush=True)
        if i in ratios and filename(N,'one_'+str(ratios[i][0])).exists():
            ref,q=ratios[i]
            out=load(N,'one_'+str(ref))
            out.update(color=colors[key[0]],proportional_to=ref,ratio=str(q))
            out['b']={k:str(expand(sympify(v)*Rational(str(q))))for k,v in out['b'].items()}
        elif not verify and N==1 and i in (7,8):
            out=compute(key,V,show)
        elif not verify and N==1 and key[1][0]==11 and key[3]:
            from v20rfdbl_chunk import compute_chunk
            compute_chunk(i,key,V,'plain'if i==10 else 'compact',early_u=i in (22,35,36))
            gc.collect()
            continue
        else:out=packed(key,V,show)
        if verify:
            old=load(N,tag)
            assert old['b']==out['b'],(i,old['b'],out['b'])
            save(N,tag+'_packed',out)
        else:save(N,tag,out)
        gc.collect()
        print('done',i,out['b'].get('-3','0'),round(monotonic()-start,2),flush=True)

if __name__=='__main__':
    from v20rfguard import guard
    guard(950)
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('N',type=int)
    p.add_argument('indices',nargs='*',type=int)
    p.add_argument('--show',action='store_true')
    p.add_argument('--verify',action='store_true')
    args=p.parse_args()
    CHECK=args.verify
    run_packed(args.N,args.indices,args.show,args.verify)

