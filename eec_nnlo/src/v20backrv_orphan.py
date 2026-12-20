"""Completeness of projected coface lists, including b-positive rows with no supported base term."""
from v20backrv_lead import *
def test(n=-1,degree=5):
    S=degrees('RV')
    need=Counter();kept=Counter();examples=[]
    for i,G in groupby(read(),key=itemgetter(0)):
        L,s=S[i];V=np.array(directions('RV')[i][-1])
        table=[(d,r,R)for _,d,r,R in G if d>=degree and all(L[j]+n*V[j,1]<=0 for j in r)]
        if not table or max(d for d,r,R in table)==degree:continue
        f,V=mfamily('RV',i);J=source(f)
        g=[(d,r)for d,r,R in table]
        active=relevant(g,table,f,V,n,degree,J)
        if not active:continue
        available={tuple(r)for d,r,R in active}
        missing=[(d,r)for d,r in dictfaces()[i]if tuple(r)not in available and degree<=d<max(D for D,R,Q in active)]
        for d,r in missing:
            adj=[(e,Q1)for e,s1,Q1 in active if e>d and set(r)<=set(s1)]
            if not adj:continue
            need[d]+=1
            T=defaultdict(Q);high={}
            for e,A in adj:
                P=defaultdict(Q)
                for c,j,m,v,h,w in A:P[c,j,m,v,h]+=w
                for q,w in P.items():
                    if not w:continue
                    if q in T:assert T[q]==w
                    T[q]=w
                    high[q]=max(high.get(q,d-degree),e-degree)
            B=[(*q,w)for q,w in T.items()if w]
            if not B:continue
            cols,init,A=adjoint(f,V[r],d,J,B,n=n,k=degree,high=high)
            if not A:continue
            kept[d]+=1
            examples.append(dict(i=i,d=d,r=r,cols=cols,init=list(map(poly,init)),rows=[
                    [c,j,poly(P),Q]for (c,j),(P,Q) in sorted(A.items())]))
        if need and i%100==0:print(i,need,kept,flush=True)
    print(n,need,kept,flush=True)
    obj=dict(n=n,need=need,kept=kept,examples=examples)
    dest='orphan.json' if degree==5 else 'orphan_%d_%d.json'%(n,degree)
    filename(dest).write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':guard(860);test(*map(int,sys.argv[1:]))
