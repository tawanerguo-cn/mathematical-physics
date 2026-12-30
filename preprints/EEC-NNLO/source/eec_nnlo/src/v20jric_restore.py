"""Restore h,c as independent coordinates and project the last two axes."""
from v20jric_fast import *
from v20jric_local import Taylor as TaylorY
from v20rvjet_taylor import Taylor
from v20rvjet_fastpush import decode
def restore(W):
    gens=[ident(i)for i in (1+a,1+h,1+a+h*c)]
    _,_,A,_,H,C0,_,_=pool.gens()
    A=A+1;C0=A+H*C0;H=H+1
    basis=(A,H,C0)
    def make(Qs,r):
        if r==3:return pool.from_dict({(0,)*len(names)+(j,):q for j,q in enumerate(Qs[0][1].coeffs())if q})
        b0=defaultdict(list)
        for p,v in Qs:b0[p.get(gens[r],0)].append((p,v))
        out=pool.constant(0)
        for k in reversed(range(1+max(b0))):
            out*=basis[r]
            if k in b0:out+=make(b0[k],r+1)
        return out
    Z=defaultdict(list)
    for (p,k),v in W.items():Z[k].append((p,v))
    D={}
    for k,terms in Z.items():
        lo=defaultdict(int)
        for p,v in terms:
            for i,q in p:lo[i]=min(lo[i],q)
        mult=tuple((i,-q)for i,q in sorted(lo.items())if q)
        L=[(dict(monadd(p,mult)),v)for p,v in terms]
        assert not any(i not in gens for p,v in L for i in p)
        assert len(set(tuple(sorted(p.items()))for p,v in L))==len(L)
        z=make(L,0)
        for i,n in mult:
            for _ in range(n):
                G,R0=divmod(z,mon(i,1))
                if R0:break
                z=G;lo[i]+=1
        D[k]=tuple(sorted((i,q)for i,q in lo.items()if q)),z
        print('restored',k,len(z),flush=True)
    return decode(D)

def generate():
    G,S0=initialX()
    U,V,J,E=G
    W=None
    for e in G:
        if stage_path(e.name).exists():continue
        if e is U:
            eu.compress=fast
            W=Euler(U).run(pack(weights(),1))
        elif e is V:
            W=TaylorY(V).run(readstage(U))
        else:
            if W is None:W=readstage(V if e is J else J)
            if e is J:W=restore(W)
            print('begin',e.name,shape(W),flush=True)
            T0=Taylor(e)
            try:W=T0.run(W)
            except ValueError:
                if hasattr(T0,'miss'):print('missing',[(i,k,len(v))for (i,k),(p,v)in T0.miss.items()],flush=True)
                raise
        print('reduced',e.name,shape(W),flush=True)
        stash(e,W)
    W=readstage(E)
    print('final letters',sorted(set(str(P[q])for p,k in W for q,n in p if n<0)),flush=True)
    data=dict(axes='XYhc',gamma=gamma_key(),rows=[[[[str(P[i]),n]for i,n in p],k,list(map(str,x.coeffs()))]for (p,k),x in W.items()],
             seed=[list(map(str,v))for v in S0])
    (results/'v20jric_p_weight0.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
    return G,S0,W
if __name__=='__main__':generate()
