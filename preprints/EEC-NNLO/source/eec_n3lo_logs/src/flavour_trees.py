"""Upper bounds on quark traces for fifth- and sixth-order tree and ring cuts."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import argparse
import subprocess
import tempfile
from common import RESULTS, ROOT, digest, read_result, save_result
import external
import trees8

def count(mode, file, expected):
    with file.open("rb") as f:
        result = subprocess.run([str(external.build("flavour_trees"))], stdin=f,
                                text=True, stdout=subprocess.PIPE, check=True)
    rows, counter, failures = [],Counter(),[]
    for line in result.stdout.splitlines():
        t,*ns=line.split()
        v=list(map(int,ns))
        if t=="H":
            n,p,m,b,c,x,y,w=v
            assert n==(7 if mode==5 else mode)
            counter[p,m]+=w
            rows.append(v)
        elif t=="E":
            failures.append(v)
        else:
            assert t=="S" and v==[sum(expected.values())]
    assert counter==expected and len(rows)==len(set(tuple(row) for row in rows))
    simpler,tail=Counter(),Counter()
    k=5 if mode==5 else 6
    for n,p,m,b,c,x,y,w in rows:
        if (4*(k-2)-2*b-c)>2*k:
            assert x==y==0
            simpler[b,c]+=w
        else:
            tail[b,c,x,y]+=w
    print("mode",mode,"graph count",sum(counter.values()),"short-cycle proof",sum(simpler.values()),
          "exhaustive parity checks",sum(tail.values()),"exceptions",len(failures),flush=True)
    print(simpler,tail,flush=True)
    assert not failures and all(max(v[-3:-1])<k-2 for v in rows),failures[:2]
    return dict(table=rows, count=sum(counter.values()),short_only=sum(simpler.values()),
                direct=sum(tail.values()),bounds=dict(ns=k-4,singlet=k-5))

def compute(base=RESULTS):
    temp=ROOT/".tmp"/".tmp_n3lo_logs"/"quark_graphs"
    temp.mkdir(parents=True,exist_ok=True)
    out={}
    with tempfile.TemporaryDirectory(dir=temp) as td:
        data=Path(td)/"graphs.txt"
        small=read_result("tree_fibre.json.gz",base)["7"]
        with data.open("w",encoding="ascii",newline="\n") as fp:
            print(5,len(small["matches"]),file=fp)
            expected=Counter()
            for p,*t in small["matches"]:
                print(p,*t[:10],file=fp)
                expected[p,8]+=1
        out["five"]=count(5,data,expected)
        assert out["five"]["count"]==13500
        ring=read_result("ring7.json.gz",base)
        with data.open("w",encoding="ascii",newline="\n") as fp:
            def put(*a):
                print(*a,file=fp)
            put(7)
            expected=Counter()
            for p,d in enumerate(ring["blocks"]):
                if not d["hits"]:continue
                put(p,len(d["arms"]),len(d["sets"]),len(d["hits"]))
                for arm in d["arms"]:
                    put(len(arm),*(t for vector in arm[:2] for t in (len(vector),*vector)))
                for ls in d["sets"]:put(len(ls),*ls)
                a,b,w,s,_=d["base"]
                for i,j,top,*point in d["hits"]:
                    m=Fraction(w+2*(a+b)+s+top,w)
                    assert m.denominator==1
                    put(i,j,int(m))
                    expected[p,int(m)]+=len(d["sets"][i])*len(d["sets"][j])
            put(-1)
        out["seven"]=count(7,data,expected)
        assert out["seven"]["count"]==4389720
        prof=trees8.read_profiles(8,base)
        db=read_result("trees8.json.gz",base)["8"]
        rows=db["matches"]
        assert digest(prof)==db["profiles_digest"] and digest(rows)==db["match_digest"]
        source=Path(td)/"profiles.txt"
        source.write_text("".join("X "+" ".join(map(str,[i,u,*v]))+"\n" for i,u,t,*v in rows),
                          encoding="ascii",newline="\n")
        expected=Counter()
        with data.open("w",encoding="ascii",newline="\n") as fp:
            print(8,len(rows),file=fp)
            for p,_,n,*_rest in rows:
                m=trees8.slope(prof[p])[0]
                assert int(m)==m
                print(p,int(m),n,file=fp)
                expected[p,int(m)]+=n
            fp.flush()
            subprocess.run([str(external.build("recover_pairs")),str(source),"expand"],
                           text=True,input=external.profile_input(8,prof),stdout=fp,check=True)
        out["eight"]=count(8,data,expected)
        assert out["eight"]["count"]==7520940
    return dict(columns=["N","profile","slope","bigons","triangles","ns_loops_checked",
                         "sg_loops_checked","rows"],**out)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=RESULTS)
    args=p.parse_args()
    answer=compute(args.out)
    save_result("flavour_trees.json",answer,args.out)
    print(digest(answer))
