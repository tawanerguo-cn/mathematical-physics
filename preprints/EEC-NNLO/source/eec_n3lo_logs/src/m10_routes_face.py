"""Strict certificates and obstructions in the unregularised share variables."""
import os
from pathlib import Path
import subprocess
import sys
from common import RESULTS, flint_imports, freeze, save_result, read_result
from witness5 import matrix, solve, verify

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

def heights(lines):
    for line in lines:
        n,x,s,q=line.split()
        n,x,q=int(n),int(x),int(q)
        g=[[0]*n for _ in range(n)]
        for j in range(n):
            for i in range(j):g[i][j]=g[j][i]=int(s[j*(j-1)//2+i])
        assert len(s)==n*(n-1)//2
        c=[0,0,0,0,1,1,1,1]
        assert g[0][1]<=1 and g[0][4]==2 and g[1][4]==1
        assert all(g[i][j]<=0 for i,j in combinations(range(2,5),2))
        assert all(g[1][i]<=c[i] and g[0][i]<=c[i]+1 for i in range(2,n))
        assert all(g[i][j]<=1 for i in range(2,5) for j in range(5,n))
        assert max(map(max,g))<=2
        seen={2,3}
        for _ in range(n-5):seen.update(a for a in range(5,n) if any(g[a][i]==1+c[i] for i in seen))
        assert set(range(5,n))<=seen
        yield n,x,q,tuple(tuple(t)for t in g)

def face(g):
    n=len(g)
    r=n-2
    e=tuple(tuple(int(i==j) for i in range(r)) for j in range(r))
    a=tuple(e[i-2] for i in range(2,n) if g[0][i]==1+(i>=4))
    b=((0,)*r,)+tuple(e[i-2] for i in range(4,n) if g[1][i]==1)
    choices=[]
    for i in range(2,n):
        choices.append(([-1] if i<=4 else [])+[j for j in range(2,n) if i!=j and
                       g[i][j]>0 and g[i][j]==(j>=4)+(i>=5)])
    d,w=set(),set()
    for mask in product(*choices):
        ok={i for i,j in enumerate(mask,2)if j<0}
        for _ in range(r):ok.update(i for i,j in enumerate(mask,2) if j in ok)
        if len(ok)==r:
            d.add(tuple(mask.count(i) for i in range(2,n)))
            if mask[2]==-1:w.add(tuple(mask.count(i)+(i==4) for i in range(2,n)))
    assert d and w
    return tuple(tuple(sorted(t)) for t in (e[:2],a,b,d,w))


def sep(s):
    n=len(s[0][0])
    for mask in range(1,1<<n):
        test=lambda v:sum(x for i,x in enumerate(v) if mask>>i&1)
        group=[test(v) for b in s[3:] for v in b]
        low=any(test(v) for b in s[:3] for v in b)
        goal=mask.bit_count()
        if max(group)<=goal and not low and min(group)<goal:return mask
        if min(group)>=goal and (low or max(group)>goal):return -mask
    return 0

def audit(lines, reference=None):
    flint=flint_imports()
    grouped=Counter()
    stats=Counter()
    totals=Counter()
    for n,extra,q,g in heights(lines):
        stats[n,extra]+=1
        totals[n,extra]+=q
        if not extra:
            grouped[face(g)]+=q
    assert sum(v for (n,e),v in totals.items() if not e)==1604340
    assert sum(v for (n,e),v in totals.items() if e)==453006
    assert len(grouped)==700
    rows=[]
    result=Counter()
    for i,(key,k) in enumerate(sorted(grouped.items())):
        size=len(key[0][0])+2
        row=dict(supports=key,occurrences=k)
        split=sep(key)
        if split:
            if split>0:assert not (split & 7)
            row['separator']=split
            result[size,"upper" if split>0 else "lower"]+=k
        else:
            if reference is not None:
                w=list(map(Fraction,reference["rows"][i]["weights"]))
            else:
                w=solve(key)
            assert w is not None
            R,A,B,D,W=verify(key,w)
            mat=matrix(key)
            assert flint.fmpz_mat(list(map(list,mat))).rank()==len(mat)
            row['weights']=list(map(str,w))
            row['slack']=str(min(min(w),R-W,R+A-1,R+B-1))
            row['used']=str((size-2)*D+A+B+(size-1)*W)
            result[size,"open"]+=k
        rows.append(row)
    table=lambda v:[[*a,b] for a,b in sorted(v.items())]
    out=dict(contacts=lines,profiles=table(stats),totals=table(totals),
             status=table(result),rows=rows)
    if reference is not None:
        assert all(freeze(a['supports'])==freeze(b['supports']) for a,b in zip(out['rows'],reference['rows'],strict=True))
    return out


def program(d):
    src=Path(__file__).resolve().with_name("m10_routes_green.cpp")
    exe=d/("contacts.exe" if sys.platform=="win32" else "green")
    env=dict(os.environ,TEMP=str(d),TMP=str(d),TMPDIR=str(d))
    subprocess.run([os.environ.get("CXX","g++"),"-O3","-std=c++17",
                    str(src),"-o",str(exe)],check=True,cwd=d,env=env)
    with (d/"contacts").open("w",encoding="ascii") as f:
        subprocess.run([str(exe)],cwd=d,check=True,stdout=f)


def compute(reference=None,base=RESULTS):
    import base64,tempfile
    from m10_routes import WORK
    data=read_result("m10_routes.json.gz",base)
    WORK.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        d=Path(tmp)
        (d/"routes").write_bytes(base64.b64decode(data["routes"]))
        program(d)
        return audit((d/"contacts").read_text(encoding="ascii").splitlines(),reference)


if __name__=="__main__":
    import argparse
    from common import digest
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=RESULTS)
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    name="m10_routes_face.json.gz"
    ref=read_result(name,args.out) if args.check else None
    data=compute(reference=ref)
    if args.check:
        assert digest(data)==digest(ref)
    else:
        save_result(name,data,args.out)
    print(data["status"])
