"""Project shape 329 after the finite skew-pair reduction."""
from v20rb7_uv import *
from v20master_rr import collect,evaluate

def compact_res(h,res,debug=False):
    # The skew IBP has already removed every u and v power except the
    # low-degree terms introduced by the simple-pole normalization.

    out={}
    pending={}
    while res:
        k,z=res.popitem()
        if all(q.contains(0)for q in z.entries()):continue
        if k[0][0]=='B'and (k[0][-1]or k[0][-2]):
            pending[k]=z
        else:out[k]=z
    if pending:
        for k,z in coalesce(compress(h,pending)).items():combine(out,k,z)
    if debug:
        print('support',Counter(k[0][0]for k in out),Counter(t[0]for t in set(k[0]for k in out)),flush=True)
    return out

def skew(h,tab,N,angles=('0.5',),shift='1e-16',reg='1e-17',debug=False):
    start=time.monotonic()
    def show(*v):
        if debug:print(*v,round(time.monotonic()-start,2),flush=True)
    high=ctx.prec
    ctx.prec=475 if N<230 else 575
    keys,res,seed=skew_reduce(h,tab,debug)
    res=compact_res(h,res,debug)
    show('compressed',len(res),seed)
    specs={k[0]for k in res if k[0][0]!='T'}|{q[0]for q in forcing(h,seed)}
    ctx.prec=high
    low=Lower(h,N,specs,ap_reduce,True)
    show('connection',low.lo,low.j0,low.levels,len(specs))
    F,H=transport(h,N,low,seed)
    F=Sys(F.A.mid(),F.B.mid(),F.v.mid())
    ctx.prec=475 if N<230 else 575
    G,offset=pack(low,H,res,keys,debug,True)
    ctx.prec=high
    show('weights',offset,len(G))
    low.clear()
    return outer_fast(F.wt(0,2*h+1),G,offset,h,N,angles,shift,reg)

if __name__=='__main__':
    import sys
    ctx.prec=995
    h=C('1.043').mid()
    T=inputs((329,))
    tab=compile329(T)
    if 'probe' in sys.argv:
        st=time.monotonic()
        ans=skew(h,tab,218,('0.5','M1'),'1e-13','1e-14',True)
        print('elapsed',time.monotonic()-st,flush=True)
        ref=evaluate(collect(T),h-1,146)
        for k,v in ans.items():print(k,v['0.5'].str(15),(v['M1']/ref[k][1]-1).str(10),flush=True)
    else:
        build('329',T,tab,skew,sys.argv[1:],settings=((8,'.0027',225),(10,'.0018',245)),
              check=((211,'1e-11','1e-12'),(237,'1e-15','1e-16')),precision=1065)




