"""Integer check of the physical, Schwinger and Gram determinant gradings."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20backfan_faces import data
from v20backfan_raw import setup
from v20input import results
from v16geom import supp
from itertools import combinations
from collections import Counter,defaultdict
import json,numpy as np

def main(cut):
    D=data(cut)
    k=2+int(cut=='RR')
    E=list(combinations(range(k+2),2))
    if cut=='RR':
        pat=json.loads((results/'v20backfan_patterns_RR.json').read_text())
        records=[(m,n,H,i,j,p)for m,n,H,z,ex,arms in pat if 4<=m<=7 for i,j,p in arms]
    else:
        M=json.loads((results/'v20backfan_match_UV.json').read_text())
        H=[0,0,-1,0,1,-1]
        records=[(4,0,H,int(i),j,[x,1-x,2+y,3-y]) for i,rows in M['good'].items()for j,(x,y),w,a in rows]
    tbl=defaultdict(list)
    for m,n,H,i,j,p in records:tbl[i].append((m,n,H,j,p))
    cnt=Counter();S={}
    for i,rows in tbl.items():
        e,M,V,w,s,a=D[i]
        P,N,W=setup(cut,e,M)
        A=np.array(V)
        B=np.stack([(A@np.array(supp(f)).T).min(1)for f in P],axis=1)
        for m,n,H,j,p in rows:
            g={tuple(sorted((p[x],p[y]))):h for (x,y),h in zip(E,H)}
            r=V[j];u=[g[0,l]for l in range(2,k+2)]
            v=[g[1,l]for l in range(2,k+2)]
            sigma=min(g.values())
            assert v==r[:k]
            assert r[k:]==[sigma-min(h for (x,y),h in g.items()if z>>x&1 and z>>y&1)for z in sorted(set(e))]
            assert w[j]==1 and s[j]==m and a[j]==n
            assert min(x+y for x,y in zip(u,v))==1+sigma
            collinear=int(m==6)
            assert list(B[j])==[1+k*sigma-sum(u)-collinear,k*sigma-sum(u)-collinear,sigma],(i,m,n,H,j,p,r,B[j])
            S[i,j]=g
            cnt[m,n]+=1
    pairs=Counter()
    if cut=='RR':
        K=json.loads((results/'v20backfan_five.json').read_text())
        for i,rows in K['pairs'].items():
            i=int(i)
            e,M,V,w,s,a=D[i]
            for j,l,t,p in rows:
                pairs[t]+=1
                if t=='same':
                    assert [x+y for x,y in zip(V[j],V[l])]==[0]*k+[-2]*(len(V[j])-k)
                    continue
                for z in set(e)|{31}:
                    U=[(S[i,j][x,y],S[i,l][x,y])for x,y in E if z>>x&1 and z>>y&1]
                    assert tuple(map(min,zip(*U)))in U,(i,j,l,z,U)
                for y in (0,1):
                    U=[(0,0)]+[(S[i,j][y,x],S[i,l][y,x])for x in range(2,5)]
                    assert tuple(map(min,zip(*U)))in U
    return dict(cut=cut,determinants=sorted([m,n,z]for (m,n),z in cnt.items()),simultaneous_masks=pairs)

if __name__=='__main__':
    rows=[main(c)for c in ('UV','RR')]
    print(rows)
    (results/'v20backfan_physical.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
