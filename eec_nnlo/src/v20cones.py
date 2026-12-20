"""Exact cone counts, mass ratios and simultaneous resonances on every fan."""
from v20mfan import *
from v20sector import Pull,bits
from v20kernel import sectors_rr,sectors_rv
from fractions import Fraction
import gzip
def geometries(kind,cut):
    if kind=='mellin':return getlines('M'+cut)
    if cut=='RR':return ((r['masks'],[],r['rays'])for r in sectors_rr())
    if cut=='UV':return ((e,[],fast_rays(bare4(e)))for e,_ in getlines('UV'))
    return iter(sectors_rv())
def angle2(P):
    a=Counter()
    for m,w in P.terms():a[tuple(map(int,m[:-1]))]+=int(w)*(1 if m[-1]else 2)
    t=[a[k]for k in sorted(a)]
    assert min(t)>0
    return sum(t),t
def job(kind,cut):
    label=kind+'_'+cut;tm=time.time()
    d=json.loads(gzip.decompress((results/('v20degrees_'+label+'.json.gz')).read_bytes()))
    out=[];r=Counter();n=Counter();profile=Counter();K=Counter()
    for j,((e,M,V),(L,S)) in enumerate(zip(geometries(kind,cut),d,strict=True)):
        V=np.array(V,dtype=np.int64)
        if kind=='mellin':p=base(cut,e,M)
        else:p=factors(e,False)if cut=='RR'else rvsetup((e,M))[0]if M else bare4(e)
        t=Pull(V,p)
        A=[angle2(f)for f in p]
        faces=np.array(list(t.generators()))
        worst=max(Fraction(a[0],min(a[1][k]for k in faces[:,i]))for i,a in enumerate(A))
        if kind=='mellin':
            w=V[:,1+int(cut=='RR')]
            for m in (1,2,3):
                ids=[i for i,(h,l,s) in enumerate(zip(w,L,S))if h>0 and l<=2*h and s==m*h]
                r[m]+=len(ids)
                if ids:
                    key=sum(1<<i for i in ids)
                    n[m]=max(n[m],max((v&key).bit_count()for v in t.maximal))
                    K[m]=max(K[m],max(int(2*w[i]-L[i])for i in ids))
        out.append([t.n,len(V),len(t.maximal),len(t),str(worst)])
        if (j+1)%150==0:print(label,j+1,sum(u[3]for u in out),round(time.time()-tm,2),flush=True)
    obj=dict(mode=kind,cut=cut,families=len(out),rays=sum(z[1]for z in out),maximal=sum(z[2]for z in out),simplices=sum(z[3]for z in out),
             worst_M_over_constant=str(max(Fraction(z[4])for z in out)),max_dimension=max(z[0] for z in out),
             forward_resonant_candidates=dict(r),max_same_slope=dict(n),max_face_degree=dict(K))
    print(obj,flush=True)
    obj['rows']=out
    (results/('v20cones_'+label+'.json')).write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='utf8')
    return obj
if __name__=='__main__':
    for label in sys.argv[1:]or [m+'_'+c for m in ('point','mellin')for c in ('UV','RV','RR')]:job(*label.split('_'))
