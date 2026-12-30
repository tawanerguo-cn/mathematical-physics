"""Input for RV k=1, ell=1 at the first relative power, before the loop contraction."""
from v20rvjet_region import *
def generate():
    for src in files:
        dat=load(files[src]);scale=Q(*dat.get('multiplier',[1,1]))
        for c,E,M,T in dat['rows']:
            if M[-1].bit_count()<2:continue
            P=R.from_dict({tuple(map(int,t[3]if len(t)==4 else t[3:]))+(int(t[2]),):Q(t[0],t[1])for t in T})
            for h in range(4):
                for I in valid(M,h):
                    back=int(cov(M[I[0]],h))
                    N,A,p=index(tuple(E),tuple(M),h,back)
                    flags=set(A)|{N[i]^N[j]for i,j in combinations(range(len(I)),2)}
                    if not 7 in flags and sum(k in flags for k in [3,5,6])<2:continue
                    pp=tuple(p.index(i)for i in range(4))
                    U=P.compose(*reorder(T,pp))
                    if back:U=U.compose(*bases(N))
                    target=sum(x>>3&1 for x in A)+len(M)-len(I)+1
                    rows=defaultdict(dict)
                    for power,coef in U.terms():
                        k=target-int(power[2]+power[4]+power[5]+power[10])
                        if k<=1:rows[k][power]=coef
                    for k,d in rows.items():
                        if d:yield (c,A,N,k),R.from_dict(d)*scale
        del dat;gc.collect()
def main():
    G=defaultdict(lambda:0*u)
    for k,p in generate():G[k]+=p
    G={k:v for k,v in G.items()if v}
    print(len(G),Counter((c,n)for c,E,N,n in G),'terms',sum(map(len,G.values())),flush=True)
    assert all(0<=k[-1]<=1 for k in G)
    save_lines(results/'v20rmv_raw.jsonl.gz',([c,E,N,k,[[list(map(int,e)),str(w)]for e,w in P.terms()]]for(c,E,N,k),P in sorted(G.items())))
    for c,E,N,P in __import__('v20rvjet_scalar').rows():
        if (c,E,N,0) in G:
            assert G[c,E,N,0]==R.from_dict({tuple(e):Q(w)for e,w in P})
    return G
if __name__=='__main__':main()
