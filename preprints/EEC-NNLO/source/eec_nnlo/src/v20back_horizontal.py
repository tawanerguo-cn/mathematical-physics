"""Verifies the maximum number of horizontal co-resonances for RR."""
from v20backsel import *
from flint import fmpz_mat
from v20backjet import project

def audit():
    hist=Counter();data=[];cl=0;na=0
    for i,((e,M,V),(L,S),raw)in enumerate(zip(geometries('mellin','RR'),degrees('RR'),getlines('RR'))):
        V=np.array(V)
        G=(V[:,2]==0)&(np.array(L)<=0)
        if G.sum()<5:continue
        t=Pull(V,base("RR",e,M))
        mask=sum(1<<int(k)for k in np.flatnonzero(G))
        h=max((m&mask).bit_count()for m in t.maximal)
        hist[h]+=1
        if h<5:continue
        # Any set of five coexisting horizontal poles lies in a maximal cone.
        choices=set(tuple(q) for m in t.maximal for q in combinations(bits(mask&m),5))
        gd=[]
        for r in choices:
            if fmpz_mat(V[list(r)].tolist()).rank()==5:gd.append((5,list(r)))
        for m in set(mask&q for q in t.maximal):
            if m.bit_count()>=6 and fmpz_mat(V[list(bits(m))].tolist()).rank()==6:
                gd.append((6,list(bits(m))))
        if not gd:continue
        cl+=len(gd)
        out=support(e,V,raw[1],gd)
        if out:
            na+=len(out)
            J=source_rr(e)
            for d,r,idx in out:
                assert d==5
                cols,p,ans=project(e,V[r],d,J,[raw[1][l]for l in idx])
                assert not ans,(i,d,r)
            data.append([i,out])
        if i%50==0:print(i,h,cl,na,flush=True)
    print(hist,cl,na,len(data),flush=True)
    return dict(summary=hist,sets=cl,candidate=na,ct_vanish=na,inputs=data)
if __name__=='__main__':
    d=audit()
    (results/'v20back_horizontal.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
