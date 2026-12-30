"""Count and hash complete positive powers and check both energy reductions."""
from v20rfguard import guard
if __name__=='__main__':guard(510)
import json,gzip,hashlib,sys
from v20r01_numeric import energy
from v20r01_source import folder,selected
from v20r01_next import path
from v20input import results,Q

def digest(p):
    with p.open('rb')as f:return [p.relative_to(results).as_posix(),p.stat().st_size,hashlib.file_digest(f,'sha256').hexdigest()]

def audit(n):
    rays=list(selected())
    assert len(rays)==len({g for g,*_ in rays})==240
    group=[]
    files=[]
    for g,i,E,N,I,lo in rays:
        src=folder(n)/f's{g}.gz'
        front=path(n)/f'f{g}.gz'
        with gzip.open(src,'rt',encoding='utf8')as f:
            row=json.loads(next(f))
            assert row[:-1]==[g,i,list(E),list(N),list(I),lo,n]
        with gzip.open(front,'rt',encoding='utf8')as f:assert json.loads(next(f))==[g,n]
        group.append([g,i,row[-1]])
        files.extend((src,front))
    batch=8 if n>=2 else 16
    for i in range(0,len(rays),batch):files.append(path(n)/f'alpha{batch}_{i}.gz')
    files.extend(path(n)/v for v in ('alpha.gz','coeff.gz'))
    files.extend(results/f'v20r01_next{n}{s}.json'for s in ('','_poles'))
    terms=json.loads(files[-2].read_text(encoding='utf8'))['terms']
    poles=json.loads(files[-1].read_text(encoding='utf8'))['terms']
    assert [t for t in terms if t[3]<=-2]==poles
    assert all(k==n and d==0 and j<=0 for c,k,d,j,q in terms)
    quad=[energy(points,Q(19+8*n,8),n)for points in(28,48)]
    print('energy',n,quad,flush=True)
    assert quad[-1]['components']==7
    assert quad[-1]['max_scaled_error']<1e-7
    obj=dict(n=n,rays=group,groups=len(group),source_terms=sum(v[-1]for v in group),
             terms=len(terms),poles=len(poles),energy=quad,files=[digest(p)for p in files])
    (results/f'v20r01_next{n}_index.json').write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='utf8')
    print('checked',n,len(group),obj['source_terms'],len(terms),len(poles),flush=True)
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):audit(n)
