"""Single-colour exact coefficient checkpoint for 302, with common basis."""
from v20rb14_polar_run import *
import gzip,json
def emit(T,colour):
    T=[(i,e,[r for r in s if r[0]==colour])for i,e,s in T]
    start=time.monotonic()
    *spec,W,F,R=pre(T)
    print('prepared',time.monotonic()-start,flush=True)
    path=root/f'build/v20rb14/polar_{colour}.gz'
    path.parent.mkdir(exist_ok=True,parents=True)
    with gzip.open(path,'wt',encoding='utf8',compresslevel=1)as fp:
        print(json.dumps(spec),file=fp)
        for m,table in enumerate((W,F,R)):
            for q,v in table.items():
                print(json.dumps([m,q,[[int(a),int(b),int(c),int(w.p),int(w.q)]for (a,b,c),w in v.terms()]],separators=(',',':')),file=fp)
    print('stored',path.stat().st_size,time.monotonic()-start,flush=True)
def load302(T):
    ctx.prec=max(ctx.prec,830)
    tags=[];spec0=None
    z=[defaultdict(zero)for i in range(3)]
    for c in sorted(set(a for i,e,s in T for a,n,m,p,d in s)):
        with gzip.open(root/f'build/v20rb14/polar_{c}.gz','rt',encoding='utf8')as fp:
            tag,*spec=json.loads(next(fp))
            if spec0 is None:spec0=spec
            assert spec0==spec,(spec0,spec)
            for line in fp:
                m,q,v=json.loads(line)
                z[m][tuple(q)]+=Rr.from_dict({(a,b,k+len(tags)):Q(r,d)for a,b,k,r,d in v})
        tags.extend(tag)
    return tags,*spec0,*map(encoded,z)

def part(T,c):
    i,e,s=T[0]
    small=[(i,e,[r for r in s if r[0]==c])]
    return run(small,load302,transfer9,f'302_{c}',configs=((12,'.011',195),(16,'.007',238)),
               checks=((195,'1e-11'),(238,'1e-16')),prefix='v20rb14')

def join(T):
    i,e,s=T[0]
    docs=[json.loads((root/f'results/v20rb14_302_{c}.json').read_text(encoding='utf8'))for c in (0,1,2,4)]
    data=docs[0]
    for w in docs[1:]:
        assert data['masks']==w['masks'] and data['settings']==w['settings']
        data['records']+=w['records']
        for g in data['scaled_shift']:data['scaled_shift'][g]=max(data['scaled_shift'][g],w['scaled_shift'][g])
        for t,r in zip(data['M1_checks_b043'],w['M1_checks_b043']):t['M1_relative'].update(r['M1_relative'])
        for key,v in w['shapes'].items():data['shapes'][key]['0.5'].update(v['0.5'])
        data['values']['0.5'].update(w['values']['0.5'])
    assert len(s)==data['records']
    (root/'results/v20rb14_302.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    T=data_extra((302,))
    for c in sys.argv[1:]:
        if c=='go':
            for k in (0,1,2,4):part(T,k)
            join(T)
        elif c=='join':join(T)
        elif c.startswith('p'):part(T,int(c[1:]))
        elif c=='check':
            for i in (0,1,2,4):
                p=root/f'build/v20rb14/polar_{i}.gz'
                if p.is_file():
                    with gzip.open(p,'rt',encoding='utf8')as f:print(i,json.loads(next(f))[1:])
        else:emit(T,int(c))

