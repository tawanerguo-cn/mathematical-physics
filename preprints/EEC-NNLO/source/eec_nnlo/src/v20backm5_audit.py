"""Check the raw-to-physical chart, including the zero recoil factors."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backm5 import *
from v20backfan_raw import setup,supp
from v20backfan_faces import Faces
import numpy as np

def charts():
    raw=read(results/'v20backfan_raw_RV.json.gz')
    candidates=set()
    for i,(e,M,V,w,s,l)in enumerate(raw):
        J={j for j in range(len(V))if w[j]>0 and s[j]==5*w[j]and l[j]<=0}
        if not J:continue
        P,_,_=setup('RV',e,M)
        C=Faces(np.array(V,dtype=np.int64),P)
        assert C.degree(sum(1<<j for j in J))==1
        C.closure.cache_clear()
        candidates.update((i,j)for j in J)
    select=lanes()
    assert len(candidates)==len(select) and candidates=={(i,j)for i,j,*_ in select}
    stat=Counter()
    for r,row in enumerate(select):
        i,j,n,p,E,A,B,rev=row
        e,M,V,w,s,l=raw[i];v=V[j]
        assert len(set(p))==4 and p[1]==1-p[0]and p[2]+p[3]==5
        assert v[p[2]-2]==2-4*p[0] and v[p[3]-2]==0
        assert not p[0]or 6 in E
        def mask(I):return sum(1<<p[k]for k in range(4)if I>>k&1)
        for T,g in zip(sorted(set(e)),v[2:-len(M)],strict=True):
            I=mask(T)
            val=min(u for (x,y),u in zip(combinations(range(4),2),(0,-1,0,1,0,-1))
                    if I>>x&1 and I>>y&1)
            assert g==-2*(1+val)
        G,_,_=setup('RV',e,M)
        initial=tuple(min(sum(x*y for x,y in zip(t,v))for t in supp(g))for g in G)
        assert initial==((0,-2,-2,-1),(-4,-6,-2,-1))[p[0]]
        F=geo(A,bool(B),0,True)[1][5]
        assert 11 in E or {t[1]for t,_ in F.terms()}=={0,1}
        doc=read(path(r))
        assert doc['lane']==[i,j,n,list(p),list(E),list(A),list(B),rev]
        stat['start'+str(n)]+=1
        stat['swap'+str(p[0])]+=1
        stat['active']+=bool(doc['data'])
        stat['no6']+=int(6 not in E)
        stat['sources']+=doc['raw'];stat['kept']+=len(doc['data'])
    return dict(stat)

def residual():
    G=[];poles=Counter()
    S=defaultdict(int);R=defaultdict(int)
    for i,((A,o),rr)in enumerate(groups()):
        D,F=geo(A,o,0,True)
        V=audit(D,[Set(D).one[1]],list(range(len(A)+1)),False)
        zero_axes=[]
        for v,s,m in V:
            if s:continue
            a=[0]+v[2:];e=[x-min(a)for x in a]
            def val(P):return min(sum(x*y for x,y in zip(t,v))for t,p in P.terms())
            assert not any(v[:2])and sum(e)==1
            assert val(F[5])==2*min(a)and(not o or val(F[4])==min(a))
            zero_axes.append(e.index(1))
        h=defaultdict(Q)
        for r,E in rr:
            for c,l,n,k,d,x,y,p,s,*z in read(path(r))['data']:
                if n==-1:
                    w=Q(z.pop())
                    h[c,l,k,d,x,y,E.count(13),E.count(11),s,*z]+=w
        assert not any(h.values())
        U=read(name(i,False,0));W=read(name(i,True,0))
        assert U['terms']==W['terms']and U['order']!=W['order']
        assert U['source']==W['source']==[r for r,E in rr]
        for c,n,j,v in U['terms']:
            assert n==0
            poles[j]+=1;S[c,n,j]+=sp.sympify(v)
        for st in (-1,-4):
            assert read(name(i,False,st))['terms']==[r for r in U['terms']if r[2]<=st]
        G.append(dict(i=i,axes=len(V),zero=sorted(zero_axes),lp_keys=len(h),
                      order=U['order'],check=W['order'],weight=U['weight']))
    assert all(sp.expand(x)==0 for x in S.values())
    for i,c,j,v in read(results/'v20backm5_family.json'):
        assert j==-5
        R[c]+=Q(v)
    assert not any(R.values())
    return G,sorted(poles.items())

def certificate():
    src=charts()
    G,p=residual()
    return dict(raw=src,axes=sum(g['axes']for g in G),unshifted=sum(len(g['zero'])for g in G),
                lp_keys=sum(g['lp_keys']for g in G),nonzero_group_coefficients=p,groups=G)
if __name__=='__main__':
    S=certificate()
    print({k:v for k,v in S.items()if k!='groups'})
    write(results/'v20backm5_audit.json',S)
