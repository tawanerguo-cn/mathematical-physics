"""Two leading Laurent terms of the isolated RV m=6,7 NLP residues."""
from v20rfseven_guard import install
if __name__=='__main__':install(900)
from v20backm67 import *
from hashlib import sha256
def read_part(name):return json.loads((results/('v20backm67_'+name+'.json')).read_text(encoding='utf8'))
def leading():
    direct=read_part('int_0_1016');sub=read_part('sub')
    assert direct['complete'] and len(direct['rows'])==270
    assert sub==read_part('sub_rev') and len(sub['rows'])==25
    allrows=sorted(direct['rows']+sub['rows']);assert len(allrows)==295
    B=Counter();A=Counter();cnt=Counter();byray=[]
    for r,(i,j,m,l,*other)in zip(allrows,records(),strict=True):
        assert r[:4]==[i,j,m,l]
        T=Counter()
        for n,c,p,x in r[-1]:
            assert not n and p in (-4,-3)
            x=Q(x);T[c,p]+=x;B[i,m,c,p]+=x;cnt[m,p]+=1
        col={c for c,p in T};values=[]
        for c in sorted(col):
            g=Q(1,1-m);v=g*T[c,-4]
            u=g*T[c,-3]-(4*g+Q(3,2))*T[c,-4]
            A[m,c,-5]+=v;A[m,c,-4]+=u
            if v or u:values.append([c,str(v),str(u)])
        byray.append([i,j,m,values])
    checkfile=results/'v20backrv_part_630.json'
    ref=json.loads(checkfile.read_text(encoding='utf8'))
    dif=Counter({k[:3]:q for k,q in B.items()if k[0]<630 and k[3]==-4})
    ncomp=0
    for i,X in ref['by_family']:
        if i>=630:continue
        for c,m,j,u in X:
            if m in (6,7):
                assert j==1
                dif[i,m,c]-=Q(u);ncomp+=1
    assert not any(dif.values())and ncomp==93
    assert not any(A.values()) and not any(B0 for B0 in (sum(x for (i,k,c0,p0),x in B.items()if k==m and c0==c and p0==p)for m in(6,7)for c in range(len(colors))for p in(-4,-3)))
    out=dict(cut='RV',scope='m=6 and 7 at y^0; y^(m b) stripped; b=-epsilon, Born dz',
             by_ray_fields=['family','ray','m','values [[color,b^-5,b^-4]]'],
             normalizations='Both G_3 and B((1-m)b,3+4b) are included in by_ray and totals',
             by_ray=byray,totals=[[colors[c],m,p,str(A[m,c,p])]for m in(6,7)for c in range(len(colors))for p in(-5,-4)],
             moments=[[i,m,c,p,str(q)]for (i,m,c,p),q in sorted(B.items())if q],
             nonzero_before_prefactor=[[m,p,n]for (m,p),n in sorted(cnt.items())],
             checkfile=checkfile.name,check_sha256=sha256(checkfile.read_bytes()).hexdigest(),comparisons=ncomp)
    save('_sum',out)
    print('matched',ncomp,'nonzero',cnt,flush=True)
if __name__=='__main__':leading()
