"""Reproducible low-memory driver for RV k=l=0, routing group 62."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfourzero_beta import *
from v20rfourzero_pack import allpack
def complete():
    N,E,ids,plan=params()
    if not (root/'raw62.gz').exists():getraw();gc.collect()
    with gzip.open(root/'raw62.gz','rt',encoding='utf8')as fp:
        cols=sorted({int(l.split(',',1)[0][1:])for l in fp})
    out=[];profiles=[]
    for c in cols:
        path=root/f'pack_{c}.json'
        if not path.exists():allpack(c);angular.cache_clear();gc.collect()
        for col,n in load(path):
            files=[tag(col,n,'beta'+str(k)).with_suffix('.json')for k in range(2)]
            if not all(f.exists()for f in files):
                project(c,n);cacheclear();gc.collect()
            T=defaultdict(lambda:s.S.Zero);P=[]
            for f in files:
                V,p=load(f);P.extend(p)
                for h,z in V.items():T[int(h)]+=s.sympify(z)
            V={h:s.expand(z)for h,z in T.items()}
            assert not any(z.free_symbols for z in V.values())
            out.extend([colors[col],n,0,h,str(z)]for h,z in V.items()if z)
            profiles.append([col,n,P])
            status('final',colors[c],n,{h:str(z)for h,z in V.items()if z})
    obj=dict(N=N,E=E,plan=plan,ids=ids,limit=0,terms=sorted(out),profiles=profiles)
    if outpath.exists():assert load(outpath)['terms']==obj['terms']
    else:save(outpath,obj)
    status('saved',outpath.name,len(out),sha256(outpath.read_bytes()).hexdigest())
if __name__=='__main__':complete()
