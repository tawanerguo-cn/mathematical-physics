"""Independent unpinched Gaussian check of K3q3 at epsilon^1, E=(3,6,9)."""
from v20penraw import *
from v20rvjet_assembly import fetch, A3, P

def one(c,e,det,neg,order=None,show=False):
    ctx.cap=17
    D,E=make(c,e,det,neg)
    if order is None and e==(3,5,10):
        from v20lastpath import search0
        I=tuple(sorted({k for t in D for k in range(12)if deg(t)[k]}))
        order=search0(D,I)[0][5]
    order=order or ((5,3,4)+tuple(range(6,6+len(neg)))+((2,1)if det==0 else (0,1)))
    N=len(order)+2
    rays=audit(D,E,list(order),False)
    assert not any(slope==0 and val<=0 for _,slope,val,*rest in rays)
    K=mzv(min(N,7));C=K.base
    A=vectors(E,N)
    for i,j in enumerate(order):
        if show:print('run',j,C.nrows(),len(A),flush=True)
        assert C.nrows()<=880 and C.nrows()*len(A)<330000
        L=Stage(D,order[i:])
        q=Set(D).lookup.get(L.x0)
        drop=q is None or all(u[q]>=0 for u in A)
        if i+1==len(order):
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            h=terminal(A,L)
            rank=C.nrows()
            leading=next((i for i,row in enumerate(h.tolist()) if any(row)),N+1)
            assert N-leading<=K.N
            vals=resolved(L,C,K,h,show=show)
            break
        assert all(t==1 for a in L.flags for i0,t in a),L.flags
        D,C=L.advance(C,K,drop)
        A=fast(A,L)
    F=pref0(N)
    G=[sy.expand(sum((-2)**j*F[i-j]for j in range(i+1)))for i in range(N+1)]
    out={j-len(order)-1:sy.expand(sum(vals[i]*G[j-i]for i in range(j+1)))for j in range(N+1)}
    assert all(not v for k,v in out.items()if k < -6)
    return dict(c=c,E=e,det=det,neg=neg,order=order,rank=rank,rays=len(rays),weight=N-leading,
                b={j:out.get(j,sy.S.Zero)for j in P})

def run(c,e,show=False):
    file=results/('v20rvjet_direct_'+c+'_'+'_'.join(map(str,e))+'.json')
    data=json.loads(file.read_text(encoding='utf8')) if file.exists() else {}
    for det in (1,2,0):
        for neg in sorted(masks(c,e,det),key=len,reverse=True):
            name=str(det)+'_'+''.join(map(str,neg))
            if name in data:continue
            print('begin',c,e,det,neg,flush=True)
            out=one(c,e,det,neg,show=show)
            print('end',out['rank'],out['weight'],flush=True)
            data[name]=out
            file.write_text(json.dumps(data,default=str,indent=1)+'\n',encoding='utf8')
    d={p:sy.expand(sum(A3({str(k):str(v)for k,v in z['b'].items()})[p] for z in data.values()))for p in P}
    J=fetch('v20jpent_answer')
    ref=next((A3(t['A3_RV_b']) for t in J['terms'] if t['color']==c and tuple(t['E'])==e),None)
    if ref is not None:
        print('delta', [sy.expand(d[k]-ref[k])for k in P])
        assert d==ref
    return d
if __name__=='__main__':
    import sys
    run('FFF',(3,5,10) if '--ten'in sys.argv else (3,6,9),show='--show'in sys.argv)

