"""Exact obstruction test for the seven-particle part of the k-B=2 cores, §100."""
from collections import Counter, defaultdict
import argparse
from pathlib import Path
import os
import subprocess

from common import RESULTS, ROOT, digest, read_result, save_result
from flavour_core import sides
from external import profile_input
from graphs import shape
from trees8 import read_profiles

NAME="core_seven.json"


def support(side):
    """Recover rooted cyclic order from actual incidence, check every two-forest."""
    root, vertices, edges, ports=side
    rec=[]
    bridges, loops=shape(side,rec)
    assert len(rec)==len(loops)
    pieces=[]
    for block,(k,rank,alpha,beta) in zip(rec,loops):
        assert 3<=k<=5 and rank==1 and len(set(block))==k
        assert alpha==tuple((j,)for j in range(k))
        incident=defaultdict(list)
        for i,(a,b)in enumerate(block):
            incident[a].append((i,b))
            incident[b].append((i,a))
        assert len(incident)==k and all(len(e)==2 for e in incident.values())
        other=defaultdict(set)
        for a,b in edges:
            if (a,b)not in block:
                other[a].add(b)
                other[b].add(a)
        def branch(v):
            nxt,seen={v},set()
            while nxt:
                a=nxt.pop()
                seen.add(a)
                nxt.update(other[a]-seen)
            assert len(set(incident)&seen)==1
            return (root in seen,sum(1<<i for i,x in enumerate(ports)if x in seen))
        branches={v:branch(v)for v in incident}
        start,=[v for v,(b,_)in branches.items() if b]
        route,order=[],[]
        v=start
        while True:
            edge,v=next((q,u)for q,u in incident[v]if q not in order)
            order.append(edge)
            if v==start:break
            route.append(branches[v][1])
        assert len(order)==k and min(route)>0 and sum(route)+branches[start][1]==127
        expected={}
        for i in range(k):
            for j in range(i+1,k):
                val=sum(route[i:j])
                if val.bit_count()>=2:
                    expected[tuple(sorted((order[i],order[j])))]=val
        assert expected==dict(beta)and len(set(expected.values()))>1
        pieces.append(tuple(route))
    return bridges,tuple(pieces)


def catalogue(data):
    entries=[]
    for i,row in enumerate(data["cuts"]):
        if row["N"]!=7:continue
        edges=[]
        cycles=[]
        for side in sides(data,row):
            g,b=support(side)
            edges.extend(g)
            cycles.extend(b)
        k=row["k0"]
        assert len(cycles)==k-5
        assert len(edges)+sum(len(x)+1 for x in cycles)==10+3*(k-5)
        entries.append((i,k,tuple(edges),tuple(cycles)))
    assert Counter(x[1]for x in entries)=={7:418,8:32}
    return entries


def positive_examples(base):
    """Two unsimplified diagrams known to have moving directions, to test sensitivity."""
    trees=read_result("tree_fibre.json.gz",base)["7"]
    tree=trees["matches"][0][1:11]
    allrings=read_result("ring7.json.gz",base)["blocks"]
    for block in allrings:
        if not block["hits"]:continue
        i,j,*_=block["hits"][0]
        a=block["arms"][block["sets"][i][0]]
        b=block["arms"][block["sets"][j][0]]
        assert len(a)==1 and len(b)==3
        return [(-1,5,tuple(tree),()),(-2,6,tuple(a[0]+b[0]),(tuple(b[1]),))]
    raise AssertionError("no single-ring control")


def compiler():
    out=ROOT/"build"
    out.mkdir(exist_ok=True)
    dest=out/("core_seven.exe" if os.name=="nt" else "core_seven")
    deps=[ROOT/"src"/f for f in ("core_seven.cpp","ring7_model.hpp","ring7_rank.hpp","field.hpp","fibre.cpp")]
    if not dest.is_file()or dest.stat().st_mtime_ns<max(f.stat().st_mtime_ns for f in deps):
        subprocess.run([os.environ.get("CXX","g++"),"-std=c++17","-O3","-o",str(dest),str(deps[0])],check=True)
    return dest


def console(data,profiles,exe,loose=False):
    args=[profile_input(7,profiles).rstrip(),str(len(data))]
    for i,k,bridges,loops in data:
        args.append(" ".join(map(str,[i,k,len(bridges),*bridges,len(loops)])))
        for c in loops:args.append(" ".join(map(str,(len(c),*c))))
    call=[str(exe)]+(["--loose"]if loose else [])
    proc=subprocess.run(call,text=True,check=True,stdout=subprocess.PIPE,input="\n".join(args)+"\n")
    out=defaultdict(list)
    for line in proc.stdout.splitlines():
        q,*args=line.split()
        assert q in ("C","G","F","B","T","X","R"),line
        out[q].append(list(map(int,args)))
    return out


def compute(base=RESULTS):
    source=read_result("flavour_core.json.gz",base)
    prof=read_profiles(7,base)
    assert len(prof)==164
    entries=catalogue(source)
    tests=positive_examples(base)
    exe=compiler()
    raw=console(entries+tests,prof,exe)
    alternative=console(entries+tests,prof,exe,loose=True)
    for col in ("C","G","F","X","R"):
        assert raw[col]==alternative[col],col
    assert len(raw["T"])==len(alternative["T"])
    for v,w in zip(raw["T"],alternative["T"]):
        assert v[:4]==w[:4] and v[-3:]==w[-3:],(v,w)
    assert len(raw["C"])==452 and len(raw["F"])==164
    assert all(q[1]==k and q[0]==i and 5040%q[2]==0 for q,(i,k,*_) in zip(raw["C"],entries+tests))
    assert all(q[0]==i for i,q in enumerate(raw["F"]))
    assert sum(q[1]==0 for q in raw["F"])==163
    assert len(raw["B"])==4
    assert [r[0]for r in raw["B"]]==[5,6,7,8]
    for k,*totals in raw["B"]:
        assert totals==[sum(row[2+h] for row in raw["T"]if row[1]==k) for h in range(len(totals))]
        assert (totals[-1]>0)==(k<7),(k,totals,raw["X"][:3])
    assert not raw["X"]
    assert len(raw["T"])==4*163
    # Independent hits from the full labelled orbits in tree_fibre and ring7.
    control={(5,p):20 for p in (6,76)}
    control.update({(6,i+d):w for i,w in ((1,24),(2,4),(3,12),(5,8),(6,48)) for d in (0,70)})
    assert {(k,p):n for p,k,*_,n in raw["T"] if n}==control
    assert all(d==2 for p,k,d,num in raw["R"]if k>=7)
    assert len(raw["G"])==1
    return dict(source=digest(source),profile_source=digest(prof),measurements=len(entries)*21,
                rows=digest(entries),controls=tests,
                cut_columns=["row","k","labelled","representative"],
                by_cut=raw["C"],profile_columns=["id","theta_all"],profiles=raw["F"],
                totals_columns=["k","labelled","union_network","union_rank","chambers","lab","vertices","f"],
                labelled=raw["G"][0],totals=raw["B"],by_profile=raw["T"],
                unchecked_union_rank_totals=alternative["B"],loose_profile=alternative["T"],
                direct_coranks=raw["R"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base",type=Path,default=RESULTS)
    p.add_argument("--out",type=Path,default=RESULTS)
    args=p.parse_args()
    result=compute(args.base)
    save_result(NAME,result,args.out)
    print(result["totals"])
