"""Connected double trees in the enlarged lab and share representations.

The full-mask test is applied before any tree pair is formed. Each saved
record retains the number of uncompressed pairs satisfying both rank tests.
Use --expand PROFILE to print the corresponding binary trees as an option.
"""

import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from math import gcd
import subprocess
import tempfile
import time

from common import ROOT, RESULTS, digest, read_result, save_result
import external as ext

LAB=("single_classes","space_classes","pairs","connected","exchange_rank","reduced","binary_pairs")
FIBRE=("input","screen","slices","tested","cuts","vertices","active","rank","loose")
TEMP=ROOT/".tmp"/".tmp_n3lo_logs"


def read_profiles(n,base):
    return read_result("profiles8.json.gz"if n==8 else "order_profiles.json.gz",base)[str(n)]["profiles"]


def slope(profile):
    e,z=profile
    w=z[0][1]
    s=sum(max(row[:j])for j,row in enumerate(z)if j)-w+2*sum(e[2:])
    return tuple(Fraction(x,w)for x in [w+2*(e[0]+e[1])+s,e[0],e[1]])


def split(record,n=8):
    i,loose,count,used,*tail=record
    return i,loose,count,used,tail[:n-2],tail[n-2],tail[n-1:]


def chart(matches,profiles):
    counts=defaultdict(lambda:[0,0,0])
    for row in matches:
        i,loose,count=row[:3]
        assert 0<count<=loose
        key=','.join(map(str,slope(profiles[i])))
        t=counts[key]
        t[0]+=1;t[1]+=loose;t[2]+=count
    return dict(sorted(counts.items()))


def collect(n,labpaths,hitpaths):
    by_id=[]
    rejected=[]
    for p in labpaths:
        with p.open("r",encoding="ascii")as stream:
            for line in stream:
                if line.startswith("M "):rejected.append(int(line[2:]))
                elif line.startswith("S "):by_id.append(list(map(int,line.split()[1:])))
    assert all(len(row)==len(LAB)+1 for row in by_id)
    sums={k:sum(row[j+1]for row in by_id)for j,k in enumerate(LAB)}
    totals=Counter()
    raw=[]
    for p in hitpaths:
        lines=p.read_text(encoding="ascii").splitlines()
        counts,=ext.tagged(lines,"S")
        assert counts[0]==n and len(counts)==len(FIBRE)+1
        totals.update(dict(zip(FIBRE,counts[1:])))
        raw.extend(ext.tagged(lines,"X"))
    assert totals['input']==sums['reduced']
    assert totals['rank']==len(raw)==len(set(map(tuple,raw)))
    assert totals['tested']==totals['cuts']+totals['vertices']
    return sorted(by_id),sorted(rejected),sums,dict(totals),sorted(raw)


def match_lines(n,profiles,raw,expand=False):
    TEMP.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=TEMP)as td:
        path=Path(td)/"refine.txt"
        path.write_text("".join("X "+" ".join(map(str,row))+"\n"for row in raw),encoding="ascii")
        args=[str(ext.build("recover_pairs")),str(path)]
        if expand:args.append("expand")
        proc=subprocess.run(args,input=ext.profile_input(n,profiles),stdout=subprocess.PIPE,
                            check=True,text=True)
    lines=proc.stdout.splitlines()
    info,=ext.tagged(lines,"S")
    matches=[]
    for j,a,b in ext.tagged(lines,"R"):
        assert j==len(matches)
        i,loose,*rest=raw[j]
        assert loose==a
        matches.append([i,a,b,*rest])
    assert len(matches)==len(raw)
    assert info==[n,len(matches),sum(r[2]for r in matches)]
    return matches,ext.tagged(lines,"P")


def recover(records,profiles,n=8):
    raw=[[i,a,*rest]for i,a,b,*rest in records]
    checked,pairs=match_lines(n,profiles,raw,True)
    assert checked==records
    return pairs


def check_seven(pairs,matches,base):
    def normalize(row):
        i,*arms=row
        a,b=arms[:5],arms[5:10]
        return [i,*min(a,b),*max(a,b),*arms[10:]]
    reference=sorted(map(normalize,read_result("tree_fibre.json.gz",base)["7"]["matches"]))
    full=[]
    for j,*trees in pairs:
        i,_,_,_,c,q,_=split(matches[j],7)
        full.append([i,*trees,*c,q])
    assert sorted(full)==reference and len(full)==13500
    return digest(reference)


def report(n,profiles,labpaths,hitpaths,base):
    by_id,rejected,totals,cut,raw=collect(n,labpaths,hitpaths)
    matches,pairs=match_lines(n,profiles,raw,n==7)
    ans=dict(profiles_digest=digest(profiles),by_id=by_id,master_rejected=rejected,
             lab=totals,share=cut,matches=matches,match_digest=digest(matches),
             branches=chart(matches,profiles),binary=sum(r[2]for r in matches))
    if n==7:ans['full_pair_digest']=check_seven(pairs,matches,base)
    inspect(n,profiles,ans)
    return ans


def inspect(n,profiles,row):
    assert digest(profiles)==row['profiles_digest']
    assert sorted([v[0]for v in row['by_id']]+row['master_rejected'])==list(range(len(profiles)))
    expected={j for j,(e,z)in enumerate(profiles)
              if min(e[i]+e[k]+z[i][k]for i,k in combinations(range(n),2))>0}
    assert sorted(expected)==row['master_rejected']
    assert row['lab']=={key:sum(v[j+1]for v in row['by_id'])for j,key in enumerate(LAB)}
    matches=row['matches']
    assert digest(matches)==row['match_digest']
    assert row['branches']==chart(matches,profiles)
    assert row['share']['input']==row['lab']['reduced']
    assert row['share']['rank']==len(matches)==len(set(map(tuple,matches)))
    assert row['share']['loose']==sum(x[1]for x in matches)
    assert row['binary']==sum(x[2]for x in matches)
    assert all(split(x,n)[5]==1 and profiles[x[0]][1][0][1]==1 for x in matches)
    if n==7:
        assert len(matches)==68 and row['binary']==13500 and len(expected)==1
    else:
        assert n==8 and len(expected)==35 and len(matches)==7416 and row['binary']==7520940
        assert sorted(row['branches'])==sorted([f'{s},{a},{1-a}' for s in [8,9,10,11,14]for a in [0,1]]+['11,1,1'])
    return True


def search(n,base,jobs):
    profiles=read_profiles(n,base)
    raw=ext.profile_input(n,profiles)
    pair_exe=str(ext.build('reduced_pairs'))
    shape_exe=str(ext.build('grounded'))
    jobs=min(jobs,32)
    step=min(4*jobs,32)if n==8 else 1
    assert jobs>=1
    TEMP.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=TEMP)as td:
        folder=Path(td)
        def task(index):
            lab=folder/f"lab{index}.txt"
            hits=folder/f"hit{index}.txt"
            with lab.open("w",encoding="ascii")as f:
                subprocess.run([pair_exe,str(step),str(index)],text=True,input=raw,stdout=f,
                               stderr=subprocess.PIPE,check=True)
            with hits.open("w",encoding="ascii")as f:
                subprocess.run([shape_exe,str(lab)],text=True,input=raw,stdout=f,
                               stderr=subprocess.PIPE,check=True)
            return lab,hits
        start=time.monotonic()
        items=[]
        with ThreadPoolExecutor(max_workers=jobs)as pool:
            for future in as_completed([pool.submit(task,j)for j in range(step)]):
                items.append(future.result())
                print("two charts",n,len(items),"/",step,round(time.monotonic()-start,2),flush=True)
        return report(n,profiles,*zip(*items),base)


def compute(base=RESULTS,jobs=4):
    return {str(n):search(n,base,jobs)for n in (7,8)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=RESULTS)
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--expand",type=int)
    args=parser.parse_args()
    if args.expand is not None:
        profiles=read_profiles(8,args.out)
        targets=[r for r in read_result("trees8.json.gz",args.out)['8']['matches']if r[0]==args.expand]
        if not targets:parser.error("Profile has no matching rows.")
        for j,*trees in recover(targets,profiles):print(j,*trees)
    else:
        obj=compute(args.out,args.jobs)
        save_result("trees8.json.gz",obj,args.out)
        for n,row in obj.items():print(n,row["branches"],row["binary"],row["match_digest"])
