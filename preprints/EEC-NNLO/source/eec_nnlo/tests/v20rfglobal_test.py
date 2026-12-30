"""Replay all paths from factor supports without running the search."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from v20rfglobal_mixed import *
from v20rfglobal_cut import check
from hashlib import sha256
import sys
def read_json(name):return json.loads((results/name).read_text('utf8'))
def canon(h):return json.loads(json.dumps(h))
def run(full=False):
    W=load()
    if full:
        T,P=support()
        assert dict(P)=={tuple(map(tuple,row[:3])):row[3]for row in W['physical']}
        assert dict(T)==allkeys() and maximal(T)==read()
    assert sum(h[3]for h in W['physical'])==875609
    if full:
        count=0
        for j,I,J,V in base_rows():
            if set(I)-{15}!={13,14}:continue
            for _,_,X,D,_,_ in V:
                a,f,i,h,l=D;z=I.count(15)-1-sum(D)
                m=(1+X[0]-z-a-f,1+X[1]-z-i-h,X[2]-a-i-l,X[3]-f-h-l)
                assert min(m)>=0 and m[2]+m[3]<=3 and z+3-j>=0
                assert all(t>=w for t,w in zip(D,(0,-1,-1,-1,-2)))
                count+=1
        assert count==49285
        from v20rfglobal_twin import universal_checks
        twin=universal_checks()
        assert canon(twin)==read_json('v20rfglobal_twin.json')
        print('twin',count,twin['ray_count'],twin['commutators'],flush=True)
    paths=read_json('v20rfglobal_paths.json')
    assert [h['key']for h in paths]==canon(relevant())
    R=Counter()
    for h in paths:
        k=tuple(map(tuple,h['key']))
        assert len(h['plans'])==1+int(k in TRIANGLES)
        for j,q in enumerate(h['plans']):
            C=q['chart']
            if k in TRIANGLES:assert C==['triangle',j]
            else:assert C[0]in ('gaussian','rescaled')
            assert canon(entry(k,chart(k,C),tuple(q['axes'])))==q
            R[C[0],q['signed']]+=1
    M=read_json('v20rfglobal_mixed.json')
    assert [(h['mode'],h['edge'])for h in M]==[
        (i,j)for i in range(3)for j in range(5 if i==2 else 3)]
    for q in M:
        K,V=mixed(q['mode'],q['edge'])
        assert sorted(V)==sorted(q['axes']) and len(V)<=7
        L=verify(K,q['axes'])
        assert canon(L)==q['layers']
        assert {u for h in L for v in h['letters']for u in v}<={'-1','1'}
    C=check()
    assert canon(C)==read_json('v20rfglobal_cut.json')
    H=Counter()
    for A,p,J,c in W['physical']:
        key=tuple(sorted(set(A)-{15}))
        if len(key)==2:group=str(key)
        elif 15 not in A:group='no_W'
        elif tuple(p)in ((0,3,4),(1,2,4),(0,1,2,3)):group='cycles'
        else:group='tree'
        H[group]+=c
    print('source',len(W['physical']),sum(H.values()),dict(H))
    print('paths',len(paths),sum(R.values()),dict(R))
    print('mixed',len(M),dict(C['counts']))
    print('input sha256',sha256((results/'v20rfour_rows.jsonl.gz').read_bytes()).hexdigest())
if __name__=='__main__':run('--full'in sys.argv)
