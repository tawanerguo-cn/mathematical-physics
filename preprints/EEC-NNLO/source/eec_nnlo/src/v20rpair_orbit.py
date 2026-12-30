"""Exact orbit sum of the measured-pair and spectator interchanges.

The chart with a 7 and exactly one of {5,6} is already oriented
by v20rpair.physical; it has no remaining 01 symmetry in this chart.
"""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from functools import lru_cache
from v20rpair import order,relabel
from v20rpair_fast import build,setup,results
from v20rpair_proj import parse,small,norm
from collections import Counter
import sys,json,subprocess
import sympy as s
@lru_cache(None)
def permutations(E):
    C=[]
    for u,v in [(3,4),(4,3)]:
        for i,j in [(0,1),(1,0)]:
            if i and 7 in E and 5 in E:continue
            perm=(i,j,2,u,v)
            e=tuple(sorted(relabel(m,perm)for m in E))
            L=tuple(order.index(tuple(sorted((perm[h],perm[k])))) for h,k in order)
            C.append((e,L))
    e=min(z[0]for z in C)
    return e,[q for E1,q in C if E1==e]
def canonical(E,m,sh,w):
    e,L=permutations(E)
    u,v=min((tuple(m[j]for j in p),tuple(sh[j]for j in p[:3])) for p in L)
    return e,u,v,w
def source(n,c):
    file=build/f'v20rpair_{n}.txt'
    if not file.exists():file=setup(n)
    out=build/f'v20rpair_orbit{n}_{c}.txt'
    D={};before=Counter();after=Counter()
    with file.open('r',encoding='ascii')as f,out.open('w',encoding='ascii')as g:
        head=next(f);g.write(head)
        for i in range(int(head.split()[1])):g.write(next(f))
        for line in f:
            if int(line[0])!=c:continue
            z=tuple(map(int,line.split()))
            key=canonical(z[1:7],z[7:17],z[17:20],z[20])
            before[z[20]]+=1
            if key in D:D[key]=tuple(a+b for a,b in zip(D[key],z[21:]))
            else:D[key]=z[21:]
        for (E,m,sh,w),row in sorted(D.items()):
            if any(row):
                after[w]+=1
                print(c,*E,*m,*sh,w,*row,file=g)
    print('orbit',n,c,dict(before),dict(after),flush=True)
    return out
def evaluate(n,c):
    from v20rpair_axis import make
    p=build/f'v20rpair_orbit{n}_{c}.out'
    if not p.exists():
        a=build/'v20rpair_axis.txt'
        if not a.exists():make()
        f=source(n,c)
        tmp=p.with_suffix('.part')
        subprocess.run([build/'v20rpair_proj.exe',f,str(c),tmp,a],check=True)
        tmp.replace(p)
    R={j:s.S.Zero for j in range(-6,-1)}
    new={}
    for sev,T in enumerate(parse(n,p)):
        if not T:continue
        u=small(sev).contract(T)
        v=norm(n,sev,{j-3:x for j,x in u.items()if j>=-3})
        new[sev]=v
        for k,x in v.items():R[k]+=x
    R={k:s.expand(v)for k,v in R.items()}
    print('A',n,c,R,flush=True)
    refs=[results/(f'v20rpair_{n}_schur_part{c}_{j}.json' if n<4 else f'v20rpair_pole{n}_{c}_{j}.json')for j in (0,1)]
    if all(f.exists()for f in refs):
        for sev,f in enumerate(refs):
            old=json.loads(f.read_text())
            assert all(not s.expand(x-s.sympify(old[str(k)]))for k,x in new[sev].items())
        print('orbit checked',n,c,flush=True)
    else:
        assert n>=4
        for sev,f in enumerate(refs):f.write_text(json.dumps(new[sev],default=str,indent=2)+'\n',encoding='utf8')
    return R
if __name__=='__main__':
    for c in map(int,sys.argv[2:]):evaluate(int(sys.argv[1]),c)
