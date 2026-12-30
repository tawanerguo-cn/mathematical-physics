"""Real singular letters at v=sqrt(1-z). Integer-power and period audits."""
from collections import defaultdict,Counter
from functools import lru_cache
from v20backvv_anchor import load,P,fmpq,RES,json,gzip
from hashlib import sha256
v=P([0,1])
# Twice the original letters in v. Order dv/v, v*dv/(1-v^2),
# dv/(1-v^2), dv/sqrt(1-v^2).
trans=(((2,-2),),((0,-1),(1,-1),(2,1)),((1,1),(2,-1)),((3,-1),))
@lru_cache(None)
def rec(w):
    if not w:return [((),1)]
    return [((j,)+u,n*c)for j,n in trans[w[0]]for u,c in rec(w[1:])]
@lru_cache(None)
def mon(k):
    return (1-v)**((k+1)//2)*(1+v)**(20-k//2)
def change():
    out=[];n_in=0
    for (b,c),row in load().items():
        T=defaultdict(P)
        for (w,j,t),p in row.items():
            assert not t
            n_in+=1
            assert len(p)<=41,len(p)
            for k in (0,1):
                h=sum((mon(n)*p[n]for n in range(k,len(p),2)if p[n]),P())/fmpq(2**(len(w)+10))
                if not h:continue
                for u,v0 in rec(w):T[u,j,k]+=h*v0
        for (u,j,k),p in T.items():
            if p:out.append([b,c,u,j,k,list(map(str,p.coeffs()))])
    return n_in,out
def save():
    n,H=change()
    stats=Counter()
    for b,c,w,j,k,p in H:
        for i,q in enumerate(p):
            if q!='0':stats[(i+w.count(2)+w.count(3))%2]+=1
    d=dict(raw_rows=n,nonzero=len(H),parity=stats,alphabet=['dv/v','v dv/(1-v^2)','dv/(1-v^2)','dv/sqrt(1-v^2)'],
           comment='b,color,word,zeta,square_root,p. Each p divided by v^8(1-v^2)^(5+square_root/2).',
           sha256={p:sha256((RES/p).read_bytes()).hexdigest()for p in ('v20vv_gpl.json.gz','amplitude_angle.json')},
           rows=sorted(H))
    (RES/'v20backvv_words.json.gz').write_bytes(gzip.compress(json.dumps(d,separators=(',',':')).encode(),mtime=0))
    print(n,len(H),stats,Counter((b,j)for b,c,w,j,k,p in H))
if __name__=='__main__':
    from v20rfseven_guard import install
    install(950)
    save()
