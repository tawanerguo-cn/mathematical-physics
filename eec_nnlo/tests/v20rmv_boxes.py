"""Exact checks for direct, once-reduced and twice-reduced 00 sectors."""
from v20rmv_hard import *
from hashlib import sha256
from unittest.mock import patch
import v20rfourzero_check as independent
from v20rmv_twice import trial
def exact(i):
    N,E=list(groups())[i]
    data=cached(N,E,i)
    W=Pack(N,E,0,len(N)+3)
    packed=W.packed(data,0)
    positions={}
    for c,n in packed:
        positions.setdefault(independent.root/f'pack_{c}.json',[]).append((c,n))
    tables={independent.root/f'pack_{c}_{n}.gz':A for (c,n),A in packed.items()}
    with patch.object(independent,'load',positions.__getitem__),patch.object(independent,'restore',tables.__getitem__):
        return [independent.at_point(data,N,E,0,tuple(Q(h+k,2*h+3*k+1)for k in range(len(N)+2)))for h in (2,5)]
def compare(i,c,k,mode):
    p=dest/f'{i}_{c}_0_{k}.json'
    h=dest/f'{i}_{c}_0_{k}_{mode}.json'
    if not p.exists():raise FileNotFoundError('Generate the primary table first: '+p.name)
    if not h.exists():trial(i,c,k,mode)
    A,B=[json.loads(t.read_text(encoding='utf8'))[0]for t in (p,h)]
    assert all(not s.expand(s.sympify(A.get(j,0))-s.sympify(B.get(j,0)))for j in set(A)|set(B))
    return dict(group=i,color=c,face=k,primary=A,comparison=B,mode=mode)
def main():
    guard(870)
    rows=[compare(*a)for a in ((66,6,3,'tri'),(67,0,3,'tri'),(67,4,3,'direct'),(69,4,3,'direct'),(69,4,1,'direct'))]
    tab={str(i):exact(i)for i in (59,63,64)}
    old=json.loads((results/'v20r00_parts_45_-1.json').read_text(encoding='utf8'))['parts']
    new=json.loads((results/'v20rmv_00_45_-1.json').read_text(encoding='utf8'))['terms']
    for key,v in old.items():
        c,n=key.split('_')
        assert sorted(v)==sorted(t for t in new if t[:2]==[c,int(n)])
    names=[f'v20rmv_00_{i}_0.json'for i in (45,46,47,59,63,64,66,67,69)]
    files={n:sha256((results/n).read_bytes()).hexdigest()for n in names}
    result=dict(direct_parameters=tab,comparisons=rows,old45=sorted(old),sha256=files)
    print('exact',sum(t['exact']for q in tab.values()for t in q),'faces',sum(len(q['primary'])for q in rows),'overlap',sorted(old))
    (results/'v20rmv_boxes.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()
