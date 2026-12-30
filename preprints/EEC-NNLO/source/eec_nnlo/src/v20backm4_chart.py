"""RV m=4 Mellin faces in direct spectator variables."""
from v20rfguard import guard
if __name__=='__main__':guard(910)
from v20backface import geometries,degrees
from v20kernel import family,colors,results,edges
from v20input import save_lines,Q
from collections import Counter,defaultdict
from itertools import combinations,islice
from functools import lru_cache
import json,gzip,time,numpy as np
from flint import fmpq_poly as Poly

def filename(k):return results/f'v20backm4_{k}'
def relabel(p,m):return sum(1<<p[i]for i in range(4)if (m>>i)&1)
qB={3:0,5:0,9:-1,6:0,10:1,12:-1,7:0,11:-1,13:-1,14:-1,15:-1}
qA={k:int(k in(5,10))for k in qB}
K=(3,5,9,6,10,12)

@lru_cache(None)
def chart(e,N):
    out={}
    for x in range(2):
        for a in range(2):
            p=(x,1-x,2+a,3-a)
            ext=tuple(relabel(p,m)for m in e)
            U=tuple(relabel(p,m)for m in N)
            edge=tuple(relabel(p,m)for m in K)
            for A,q in ((True,qA),(False,qB)):
                u=[0,1-2*x]
                v=[u[k^a]for k in range(2)]
                base=tuple(v+[-int(not A)-q[relabel(p,m)]for m in sorted(set(e))])
                if A:
                    if x:continue
                    for c in range(len(N)):
                        mask=tuple(u^U[c]for u in U)
                        if sorted([v for v in mask if v.bit_count()>=2])!=[5,10]:continue
                        out[base+tuple(-int(j==c)for j in range(len(N)))]=(c,p,ext,U,edge)
                else:
                    if not any((i^j).bit_count()>=2 and q[i^j]==-1 for i,j in combinations(U,2)):continue
                    out[base+(0,)*len(N)]=(-1,p,ext,U,edge)
    return out

def matched():
    raw=json.loads(gzip.decompress((results/'v20backfan_raw_RV.json.gz').read_bytes()))
    count=0
    for i,((E,N,V),(L,S)) in enumerate(zip(geometries('mellin','RV'),degrees('RV'))):
        e,m,U,w,s,l=raw[i]
        assert e==E and m==N
        target={j:(v,q)for j,(v,q,h)in enumerate(zip(V,L,S))if v[1]<0 and h==-4*v[1]and q<=0}
        assert all(v[1]==-2 for v,q in target.values())
        ids=chart(tuple(e),tuple(m))
        for j,(u,a,b,g)in enumerate(zip(U,w,s,l)):
            if not(a>0 and b==4*a and g<=0):continue
            assert a==1
            c,p,ext,M,edge=ids[tuple(u)]
            q=qA if c>=0 else qB
            z=[0,-2]+[2-2*q[relabel(p,k)]if c>=0 else -2*q[relabel(p,k)] for k in sorted(set(e))]+[1-2*int(d==c)for d in range(len(m))]
            t=next((k for k,(v,h)in target.items()if v==z),None)
            if t is None:print('unmatched',i,u,z,target);raise ValueError
            v,h=target.pop(t)
            assert h==2*g
            count+=1
            yield i,t,j,c,p,ext,M,edge,g
        assert not target
    assert count==242

def source(a=0,b=1016):
    tasks=defaultdict(list)
    for row in matched():
        i=row[0]
        if a<=i<b:tasks[i].append(row)
    st=time.monotonic();h=Counter()
    for idx,(i,group)in enumerate(tasks.items()):
        f=family('RV',i)
        fs=filename(f'src_{i}.gz')
        if fs.exists():continue
        out=[defaultdict(Q)for u in group]
        for col in sorted(set(row[-1]for row in f.rows)):
            gen=f.loop_terms(col)
            while True:
                raw=list(islice(gen,5000))
                if not raw:break
                m=np.array([r[2]for r in raw],dtype=np.int64)
                v=np.array([r[3]for r in raw],dtype=np.int64)
                A=len(f.M)-2-(np.array([r[4]for r in raw])-v.sum(1))//2
                for k,(_,r,j,c,p,ext,N,edge,g)in enumerate(group):
                    q=qA if c>=0 else qB
                    shifts=m@np.array([q[t]for t in edge])-sum(q[t]for t in ext)
                    if c>=0:
                        deg=len(N)+shifts-2*A+v.sum(1)-v[:,c]
                    else:deg=3+A+shifts
                    if min(deg)<g:raise ValueError((i,c,g,min(deg)))
                    for z in np.flatnonzero(deg<=0):
                        u,j0,s,w,d,x=raw[z]
                        v0=tuple(s[edge.index(t)]for t in K)
                        out[k][u,int(deg[z]),int(A[z]),v0,w,j0]+=x
        def records():
            for p,z in zip(group,out):
                yield ['ray',*p]
                for key,d in z.items():
                    if d:
                        h[p[3]>=0,key[1]]+=1
                        yield [*key,str(d)]
        tmp=fs.with_suffix('.part')
        save_lines(tmp,records());tmp.replace(fs)
        if idx%10==0:print(i,round(time.monotonic()-st,2),h,flush=True)
    print('done',len(tasks),h,round(time.monotonic()-st,2),flush=True)

def read(i):
    with gzip.open(filename(f'src_{i}.gz'),'rt',encoding='utf8')as f:
        row=None
        for line in f:
            t=json.loads(line)
            if t[0]=='ray':
                if row is not None:yield row,T
                row=t[1:];T=defaultdict(Poly)
            else:
                c,g,A,p,w,h,d=t
                T[c,g,A,tuple(p),tuple(w)]+=Poly([0]*h+[Q(d)])
        if row is not None:yield row,T

if __name__=='__main__':source()

