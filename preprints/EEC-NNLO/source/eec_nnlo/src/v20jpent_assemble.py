"""Combine only the 013715 families with a vanishing maximal-cut remainder."""
import json
from pathlib import Path
import sympy as s
from v20jpent_full import families,primitive
from v20rvjet_bpent import pfile

base=Path(__file__).resolve().parents[1]/'results'
orders=range(-6,2)
colors=('FFF','FFA','FAA')
def read(path):
    return json.loads(path.read_text(encoding='utf8'))
def complete(c,E):
    return not any(primitive(c,E,j)[1]for j in range(3))
def files(c,E):
    tag=c+'_'+'_'.join(map(str,E))
    return {0:base/('v20jpent_'+tag+'_cut0kum.json'),
            1:base/('v20jric_'+tag+'_cut1.json'),
            2:base/('v20jpent_'+tag+('_cut2fixed.json'if 11 in E or 13 in E else'_cut2all.json')),4:pfile(c,E)}
def combine(rows):
    return {k:s.expand(sum(s.sympify(t.get(k,t.get(str(k),0)))for t in rows))for k in orders}
def merge48(L,ok):
    third={(c,tuple(E)):d for c,E,d in read(base/'v20jreik_cut3.json')}
    assert len(third)==48
    keys=[];rows=[];missing=[]
    for c,E in L:
        F=files(c,E)
        if any(not path.exists()for path in F.values()):
            missing.append((c,E,[i for i,x in F.items()if not x.exists()]))
            continue
        T={i:read(path)for i,path in F.items()}
        T[3]=third[c,E]
        v=combine(list(T.values()))
        assert not v[-6]and not any(t.free_symbols for t in v.values())
        rows.append(dict(color=c,E=E,N=[0,1,3,7,15],A3_RV_b=v))
        keys.append([c,list(E),[0,1,3,7,15]])
    if missing:
        print('missing',len(missing),missing[:3]);return
    assert len(keys)==(15 if ok else 33)
    totals={c:combine([r['A3_RV_b']for r in rows if r['color']==c])for c in colors}
    label='15 complete families with vanishing maximal-cut remainder.' if ok else 'Only the 5 contracted sources from 33 families. The true 5-line remainder still needs to be added. Never use this file as complete families.'
    data=dict(scope=label+' A3_RV_b, before multiplying by 16. b=-epsilon.',powers=list(orders),terms=rows)
    if ok:data.update(families=keys,A3_RV_b=totals)
    else:data.update(partial_families=keys,contracted_A3_RV_b=totals)
    name='v20jpent_answer.json'if ok else 'v20jpent_lower33.json'
    (base/name).write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
    print(name,len(L),totals,flush=True)
def main():
    assert len(families())==48
    for ok in (True,False):merge48([k for k in families()if complete(*k)==ok],ok)
if __name__=='__main__':main()

