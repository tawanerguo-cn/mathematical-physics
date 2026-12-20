"""Whole square family, arbitrary N, without the expanded angular input.
Group keys are (I, J, color). Every key is an atomic checkpoint.
"""
from v20rfsquare_q import QReduce,transport,periods,norm,outer,mult
from v20rfsquare_gen import at,seeds
from v20rfsquare import results,base_rows
from collections import defaultdict
from functools import lru_cache
from time import perf_counter
import sympy as s
import json

def keys(N,raw):
    out=set()
    for j,I,J,T in raw:
        if N+j<3:continue
        for m in range(0,N+j-2 if J else 1):
            for c in set(z[0]for z in T):
                out.add((I,J+(I[0],)*m,c))
    return sorted(out)

def transports(n=5):
    G=periods(n)
    F=transport(n,G)
    T=outer(13,G,n);P=norm(13,n)
    B=[mult([v[j]for v in T],P)for j in range(4)]
    def ev13(t):
        out=[s.S.Zero]*(n+1)
        for (j,h,l),a in t.items():
            assert h==l==-1
            V=mult(B[j],[s.Rational(str(z))for z in a.coeffs()]+[0]*(n+1))
            for k,w in enumerate(V):out[k]+=w
        return [s.expand(x)for x in out]
    return {7:F,13:ev13}

def reference(N):
    if N not in (0,1):return None
    f='v20jetsquare_answer.json'if N==0 else 'v20rfsquare_N1_answer.json'
    data=json.loads((results/f).read_text(encoding='utf8'))
    out={}
    for i,x in data['by_group_b'].items():
        a=data['audit'][i]
        I,J=tuple(a['I']),tuple(a['J'])
        for c,w in x.items():
            v=([0]+w[:-1])if N==0 else w
            out[I,J,int(c)]=[s.sympify(z)for z in v]
    return out

def run(N=2,R=None,E=None,rows=None):
    assert N>=0
    tic=perf_counter()
    if R is None:R=QReduce(6)
    if E is None:E=transports()
    if rows is None:rows=seeds(N)
    ref=reference(N)
    file=results/f'v20rfsquare_fast_N{N}.json'
    data=json.loads(file.read_text(encoding='utf8'))if file.exists()else dict(
        scope='RR, z^(N-1+3b), all squared triples with one or two 15 factors. Divide K by 16.',
        N=N,colors=['FFF','FFA','FAA','FFf','FAf'],powers=list(range(-5,1)),
        groups=[],complete=False)
    ready={(tuple(x['I']),tuple(x['J']),x['c']):x for x in data['groups']}
    def save():
        temp=file.with_suffix('.new')
        temp.write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
        temp.replace(file)
    blank=lambda:[s.S.Zero]*6
    total=[blank()for _ in range(5)]
    klist=keys(N,rows)
    if ref is not None:assert set(klist)==set(ref)
    assert set(ready)<=set(klist)
    for key in klist:
        I,J,c=key
        if key in ready:
            v=list(map(s.sympify,ready[key]['b']))
        else:
            t=at(N,I,J,c,R,rows)
            v=E[I[0]](t)
            assert not any(y.free_symbols for y in v)
            data['groups'].append(dict(I=I,J=J,c=c,b=list(map(str,v)),periods=[
                [j,h,l,list(map(str,a.coeffs()))]for (j,h,l),a in sorted(t.items())]))
            save()
        if ref is not None:assert all(s.expand(a-b)==0 for a,b in zip(v,ref[key])),(key,v,ref[key])
        for j,z in enumerate(v):total[c][j]+=z
        print('K',N,key,round(perf_counter()-tic,2),flush=True)
    data.update(complete=True,b=total,b_numbers=[[str(s.N(z,31))for z in v]for v in total],
        spectrum_b=[[s.expand(z/16)for z in v]for v in total],
        matches_expanded_input=True if ref is not None else None)
    save()
    print('done',N,len(klist),round(perf_counter()-tic,2),flush=True)
    return data

if __name__=='__main__':
    import sys
    orders=list(map(int,sys.argv[1:])) or [0,1,2]
    R=QReduce(6);E=transports();rows=seeds(max(orders))
    for N in orders:run(N,R,E,rows)

