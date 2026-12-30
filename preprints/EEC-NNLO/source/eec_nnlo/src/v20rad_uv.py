"""Certificate of unit-disc regularity for all 39 four-particle UV groups."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20radsearch import *
from hashlib import sha256
spec={
0:'m231',1:'m2314 m2341',2:'m2431',3:'m231',4:'m2341',5:'m23541',6:'m23415 m23451',
7:'m23541',8:'m23451',9:'m23451',10:'m23415 m23514',11:'m42351',12:'g3412',13:'m2341',
14:'m231',15:'m2431',16:'m2341',17:'m213',18:'m2341',19:'m231',20:'m2341',21:'m25341',
22:'m23451 r1432',23:'m24351',24:'m24351',25:'r3412',26:'m24315 m24351',
27:'m24351 m24531',28:'m24315 m24351',29:'r2341',30:'g3412',31:'g3412 t2341',
32:'m2341',33:'m24351',34:'r3412',35:'m2341',36:'m32451',37:'m231',38:'m2341'}
def physical(ch,e):
    if ch=='r':return model(0,e)
    if ch=='g':return model(5,e)
    if ch!='t':raise ValueError(ch)
    z,x,y,u,v=arena(5).gens()
    h=z*x*y;a=u*h;w=v*(y-h)
    T=(h,a,x-h-a,w-h-a,y-w+a,1-x-y+h)
    D=[sum((j for j,p in zip(T,(3,5,9,6,10,12))if m&p==p),arena(5).constant(0))for m in e]
    return frozenset(p for q in D+[gram4(T),h,y-h]for p in factors(key(q)))
def project_path(K,path):
    stats=[]
    for i in path:
        stats.append([i,len(K),*cost(K,i)])
        K=project(K,i,200)
    return roots(K),stats
def confirm(i,e,paths):
    common=None;tags=[]
    for code in paths.split():
        ch=code[0];path=tuple(map(int,code[1:]))
        if ch=='m':K,ax=seed('UV',e,())
        else:K,ax=physical(ch,e),(1,2,3,4)
        assert sorted(path)==list(ax)
        t,v=project_path(K,path)
        if ch=='m':t=tuple(sorted(zpoly(p)for p in t if len(zpoly(p))>1))
        common=set(t)if common is None else common.intersection(t)
        tags.append(dict(chart=ch,path=path,projection=v,z_factors=t))
    bad=sorted(p for p in common if not admissible(p))
    assert not bad,(i,e,bad)
    return dict(group=i,masks=e,steps=tags,common=sorted(common))
def verify():
    rows=[]
    for i,(e,m,v)in enumerate(getlines('MUV')):
        q=confirm(i,e,spec[i])
        print(i,q['common'],flush=True)
        rows.append(q)
    assert len(rows)==len(spec)==39
    out=dict(cut='UV',groups=len(rows),disc_radius=1,extra_endpoints=[0,1],
             source_sha256=sha256((results/'v20_MUV.jsonl.gz').read_bytes()).hexdigest(),rows=rows)
    (results/'v20rad_UV.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':verify()

