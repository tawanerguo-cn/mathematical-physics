"""Uniform UV/Mellin decay, intersection factors and fixed VV alphabet audit."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
import json,gzip
from hashlib import sha256
from flint import ctx,fmpz_mat
ctx.threads=1
from v20rad_uv import spec,admissible,results,base,getlines
from v20vv import archive
from collections import Counter

def newton_check():
    D=json.loads(gzip.decompress((results/'v20degrees_mellin_UV.json.gz').read_bytes()))
    c=Counter()
    B=[]
    for i,((e,m,V),(L,S))in enumerate(zip(getlines('MUV'),D,strict=True)):
        M=[]
        for p in base('UV',e,()):
            support=[tuple(map(int,d[:-1]))for d,w in p.terms()]
            assert all(w>0 and d[-1]==0 for d,w in p.terms())
            M.extend([[h-l for h,l in zip(a,support[0])]for a in support[1:]])
        rank=fmpz_mat(M).rank()
        assert rank==len(V[0])
        for v,l,s in zip(V,L,S,strict=True):
            if v[1]>=0:
                assert s>=0 and ((s and l+100*s>0) or l>0)
                c[s]+=1
        B.append(rank)
    assert len(B)==len(spec)
    return dict(newton_ranks=B,mellin_rays_x_nonnegative=sum(c.values()),b_slopes=dict(c),
                safe_real_b=100)

def uv():
    data=json.loads((results/'v20rad_UV.json').read_text(encoding='utf8'))
    U=set();n=0
    assert data['source_sha256']==sha256((results/'v20_MUV.jsonl.gz').read_bytes()).hexdigest()
    for i,(r,(e,m,v))in enumerate(zip(data['rows'],getlines('MUV'),strict=True)):
        assert i==r['group'] and list(e)==r['masks']
        a=None
        for step in r['steps']:
            s=set(map(tuple,step['z_factors']))
            a=s if a is None else a&s
            n+=1
        assert a==set(map(tuple,r['common'])) and all(admissible(p)for p in a)
        U.update(a)
    return dict(groups=data['groups'],paths=n,union_of_intersections=sorted(U),**newton_check())

def vv():
    tab=archive()
    for d,c,R,I in tab['coefficients']:
        assert len(d)==4 and c and all(isinstance(i,int) for i in d)
    records=sum(len(item)for row in tab['rows']for item in row[-1])
    assert records==16105 and len(tab['coefficients'])==7298
    return dict(blocks=len(tab['rows']),records=records,rational_functions=len(tab['coefficients']),
                poles_u=['0','1','-1','i','-i'],source_sha256=sha256((results/'v20vv_gpl.json.gz').read_bytes()).hexdigest())

if __name__=='__main__':
    out=dict(UV=uv(),VV=vv())
    print(out)
    (results/'v20rad_support.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

