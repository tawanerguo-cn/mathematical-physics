"""Rational period chart descent for the RR four-parton cluster."""
from v20rfglobal_mixed import mixed,chart,extras,sums,triangle,relevant,load,results,TRIANGLES
from v20rmvglobal_reduce import paths,cache,C,a,one,names,fact_all,layer,step,parts,coeff
from v20rfguard import guard
from functools import lru_cache
from collections import Counter
from itertools import permutations
import json,time,gc,os,psutil

def cleanup():
    if len(cache)>31000 or psutil.Process().memory_info().rss>560*1048576:
        from v20rmv_k1 import factors_h
        for f in (layer,step,parts,coeff,factors_h):f.cache_clear()
        cache.clear();gc.collect()

def source(K,axes,gauge):
    """Select the energy gauge and rename active variables."""
    h=tuple(axes)
    raw=[]
    for k in K:
        q={}
        for e,c in k:
            w=tuple(e[i]for i in h)+(0,)*(len(names)-len(h))
            assert all(not v or j in h or j==gauge for j,v in enumerate(e))
            assert w not in q
            q[w]=c
        raw.append(C.from_dict(q))
    return fact_all(raw+list(a[:len(h)]))

def read(tag):
    return json.loads((results/f'v20rfglobal_{tag}.json').read_text(encoding='utf8'))
def archive():
    for i,r in enumerate(read('paths')):
        key=tuple(map(tuple,r['key']))
        for j,P in enumerate(r['plans']):yield f'g{i}_{j}',key,P
    for i,P in enumerate(read('mixed')):yield f'm{i}',(P['mode'],P['edge']),P

def base(key,P):
    if 'mode'in P:
        K,V=mixed(*key)
        return ('mix',),K,V,()
    return chart(key,P['chart'])

def members(key,P,level):
    name,K,V,G=base(key,P)
    yield name,K,tuple(P['axes']),P.get('gauge')
    if 'mode'in P:return
    if level:
        for shape,H,A,T in extras(key):
            for g in T:
                yield shape,H,tuple(i for i in A if i!=g),g
    if level>=2:
        for shape,H,A,T in sums(key):
            for g in T:
                yield shape,H,tuple(i for i in A if i!=g),g

def solve(key,P,level):
    seen=set()
    for name,K,axes,gauge in members(key,P,level):
        F=source(K,axes,gauge)
        if F in seen:continue
        seen.add(F)
        plan=paths(F,len(axes),target=(0,1,0))
        if plan:
            assert not any(plan['score'])
            return dict(chart=name,slots=axes,gauge=gauge,**plan)

def save(H):
    path=results/'v20wglobal_plans.json'
    f=path.with_suffix('.part')
    f.write_text(json.dumps(H,separators=(',',':'))+'\n',encoding='utf8')
    os.replace(f,path)
def stored():
    p=results/'v20wglobal_plans.json'
    return json.loads(p.read_text(encoding='utf8'))if p.exists()else {}

def search(level=0,redo=False):
    start=time.time()
    H={}if redo else stored()
    for tag,key,P in archive():
        if tag in H:continue
        if not any(len(Y)>1 for r in P['layers']for Y in r['letters']):
            H[tag]=dict(original=True);continue
        ans=solve(key,P,level)
        if ans:H[tag]=ans
        print(tag, 'OK'if ans else 'MISS',len(H),len(cache),psutil.Process().memory_info().rss//1048576,round(time.time()-start,1),flush=True)
        save(H)
        cleanup()
    save(H)
    print('missing',[(tag,key)for tag,key,P in archive()if tag not in H])
if __name__=='__main__':
    guard(845)
    import sys
    search(int(sys.argv[1])if len(sys.argv)>1 else 0,'redo'in sys.argv)
