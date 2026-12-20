"""Run the detector 12 weights through the four inner axes."""
from v20jric_seed import initialX,weights,split,gamma_key,results
from v20rvjet_euler import Euler,pack,shape,Mat,P,C,Q,ident,Series,NQ
import json,gzip
def stage_path(name):return results/f'v20jric_p_corrected_{name}.json.gz'
def stash(e,W):
    ids=sorted(set(i for p,k in W for i,n in p))
    with gzip.open(stage_path(e.name),'wt',encoding='utf8',compresslevel=1)as f:
        f.write(json.dumps([e.d,[[i,[(list(map(int,p)),int(v))for p,v in P[i].terms()]]for i in ids]],separators=(',',':'))+'\n')
        for (p,k),v in W.items():
            f.write(json.dumps([p,k,list(map(str,v.coeffs()))],separators=(',',':'))+'\n')
def readstage(e,source=None):
    with gzip.open(source or stage_path(e.name),'rt',encoding='utf8')as f:
        d,T=json.loads(next(f));assert d==e.d
        remap={i:ident(C.from_dict({tuple(p):v for p,v in L}))for i,L in T}
        W={}
        for line in f:
            p,k,v=json.loads(line)
            W[tuple(sorted((remap[i],n)for i,n in p)),k]=Series(list(map(Q,v)),prec=NQ)
    return W
def orbit(G,T):
    E=G[-1];zero=Mat(E.d,E.d)
    extra=[k for k in E.next if str(P[k])in ('a^2 + a + 1','2*a + 1')]
    vecs=[]
    for i,x in enumerate(T):
        rows=vecs.copy()
        for M in E.next.values():rows.extend((M*Mat([q]).transpose()).transpose().tolist()[0]for q in vecs)
        rows.extend(y.transpose().tolist()[0]for y in split(x).values())
        Z,d=Mat(rows).rref()
        vecs=Z.tolist()[:d]
        print('reachable',i,d,[(str(P[k]),(E.next[k]*Mat(vecs).transpose()).rank())for k in extra],flush=True)
def run():
    G,S=initialX()
    orbit(G,S)
    W=pack(weights(),1)
    print('origin',shape(W),flush=True)
    for e in G:
        if stage_path(e.name).exists():
            W=readstage(e)
            print('loaded',e.name,shape(W),flush=True)
            continue
        op=Euler(e)
        try:W=op.run(W)
        except Exception:
            if hasattr(op,'bad'):print('inactive',len(op.bad),flush=True)
            raise
        print(e.name,shape(W),flush=True)
        stash(e,W)
    data=dict(axes='XYhc',gamma=gamma_key(),rows=[[[[str(P[i]),n]for i,n in p],k,list(map(str,x.coeffs()))]for (p,k),x in W.items()],
             seed=[list(map(str,v))for v in S])
    (results/'v20jric_p_weight0.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()
