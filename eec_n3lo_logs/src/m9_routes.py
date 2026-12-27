"""Recover the labelled k=6 slope-nine cuts. Single worker, Python -B."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import struct
import json

for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"

from common import RESULTS, ROOT, digest, read_result, save_result
from loops3_match import raw_sides as five_sides
from planar5 import cases
from rings6 import raw_sides as six_sides
from theta6 import read_record,slope
from theta6_compare import decode
from single_shapes import unpack
from ring7 import expand

SOURCE=ROOT/"src"/"m9_routes.cpp"
NAMES=["K","P","T+ring","T+bubble","T+triangle","6R","6R+bubble","6R+triangle",
       "6T-1","6T-2","6T-3","7-2","7-6","7-8","7-bubble","7-triangle","8-35","8-113"]


def bits(v):
    return sum(x<<i for i,x in enumerate(v))


def side(root,at,edges):
    v=1+max(root,*at,*(x for e in edges for x in e[:2]))
    assert (3*v-1-len(at))==2*len(edges)
    return bytes((v,root,*at,*(x for e in edges for x in e)))


@lru_cache(None)
def degrees(n,E,groups):
    return tuple(min((int(E>>i&1)+int(E>>j&1)+int(any(g>>i&g>>j&1 for g in groups))
                      for i,j in combinations(range(n),2) if m>>i&m>>j&1),default=0)
                 for m in range(1<<n))


@lru_cache(110000)
def branched(n,E,groups,masks,ring=(),powers=(),extra=None):
    val=degrees(n,E,groups)
    full=(1<<n)-1
    edges=[]
    at=[-1]*n
    nodes=1
    def chain(m,p):
        nonlocal nodes
        if m.bit_count()==1:
            at[m.bit_length()-1]=p
            return
        if extra==(2,m):
            edges.extend([(p,nodes,val[m]),(nodes,nodes+1,val[m]),(nodes,nodes+1,val[m])])
            p=nodes+1
            nodes+=2
        v=0
        if p is not None:
            v=nodes
            nodes+=1
            edges.append((p,v,val[m]))
        if m==sum(ring) or extra==(3,m):
            if m==sum(ring):
                blocks,labels=ring,powers
            else:
                blocks,labels=[1<<i for i in range(n) if m>>i&1],[val[m]]*3
            assert len(blocks)+1==len(labels)
            prev=v
            for piece,g in zip(blocks,labels):
                z=nodes
                nodes+=1
                edges.append((prev,z,g))
                chain(piece,z)
                prev=z
            edges.append((prev,v,labels[-1]))
            return
        child=[i for i in masks if i!=m and i&m==i]
        child=[i for i in child if not any(i!=j and i&j==i for j in child)]
        rest=m^sum(child)
        child.extend(1<<j for j in range(n) if rest>>j&1)
        assert len(child)==2
        for h in child:
            chain(h,v)
    chain(full,None)
    return side(0,at,edges)


def generate(kind,base):
    if kind==5:
        data=read_result("loops3_matches.json.gz",base)
        for ix,(row,ins,name,m) in enumerate(cases(data)):
            if m!=9: continue
            t=(0 if name=="K" else 1 if name=="P" else 2 if ins is None else 3 if ins[1]=="bubble" else 4)
            arms=[]
            for r,_,edges,at in five_sides(data,row,ins):
                arms.append(side(r,at,[(x,y,-d) for x,y,d in edges]))
            yield t,ix,1,0,1,4,*arms
    elif kind==60:
        data=read_result("rings6.json.gz",base)
        for mixed in (False,True):
            for ix,row in enumerate(data["insertions" if mixed else "matches"]):
                if row[-1]!=9:continue
                dated=data["one_ring"][row[0]] if mixed else row
                if dated[0]>=8:continue
                assert dated[0]==0
                t=5 if not mixed else (6 if row[2]==2 else 7)
                arms=[]
                for r,_,links,at,orders in six_sides(data,row,mixed=mixed):
                    arms.append(side(r,at,[(*e,d) for e,d in zip(links,orders,strict=True)]))
                yield t,ix,1,1,bits(data["profiles"][0][0]),bits(dated[4:8]),*arms
    elif kind==61:
        data=read_result("theta6.json.gz",base)
        for ix,entry in enumerate(data["records"]):
            row,top,mult,left,right=read_record(entry)
            if not left or slope(row,top)[0]!=9:continue
            obj=decode(data,ix)
            key=data["external_id"][ix]
            assert key in (1,2,3) and obj["E"][:2]==(1,0)
            yield 7+key,ix,mult,0,bits(obj["E"]),bits(obj["c"]),*(side(*a) for a in obj["sides"])
    elif kind==7:
        data=read_result("ring7.json.gz",base)
        for t,key in enumerate((2,6,8),11):
            e,L=data["profiles"][key]
            q=(bits(e),tuple(bits(row)+(1<<i) for i,row in enumerate(L) if any(row)))
            assert all(L[i][i]==0 for i in range(7))
            for ix,(l,r,c) in enumerate(expand(data["blocks"][key])):
                if max(r[2])!=(1 if key==6 else 2):continue
                assert c[-1]==1
                yield t,ix,1,1,q[0],bits(c[:-1]),branched(7,*q,tuple(l)),branched(7,*q,*map(tuple,r))
        tab=read_result("tree_fibre.json.gz",base)["7"]
        assert digest(tab["matches"])==data["one_scale"]["tree_sha256"]
        e,L=tab["profiles"][6]
        q=(bits(e),tuple(bits(row)+(1<<i) for i,row in enumerate(L) if any(row)))
        n=0
        for row in tab["matches"]:
            if row[0]!=6:continue
            for a in range(2):
                left=tuple(row[1+5*a:6+5*a])
                right=tuple(row[6-5*a:11-5*a])
                for M in right:
                    if degrees(7,*q)[M]!=1:continue
                    for typ in ((2,3) if M.bit_count()==2 else (2,)):
                        yield 12+typ,n,1,1,q[0],bits(row[11:16]),branched(7,*q,left),branched(7,*q,right,extra=(typ,M))
                        n+=1
        assert n==43884
    else:
        assert kind==8
        data=read_result("single_shapes.json.gz",base)["by_id"]
        for t,k,g in ((16,"35",(195,)),(17,"113",(35,192))):
            src=data[k]
            e=bits(src["E"])
            i=0
            for fib in src["fibres"]:
                for l,r,c in unpack(fib,src["shares"]):
                    yield t,i,1,1,e,bits(c),branched(8,e,g,l),branched(8,e,g,r)
                    i+=1
            assert i==src["pairs"]
    branched.cache_clear()


def source(base,path,groups=(5,60,61,7,8),limit=0):
    hist=Counter()
    with path.open("wb") as f:
        for kind in groups:
            used=Counter()
            for t,ix,mult,p,e,c,l,r in generate(kind,base):
                if limit and used[t]>=limit:continue
                n=5 if t<5 else 6 if t<11 else 7 if t<16 else 8
                assert ((len(l)+len(r))==64-n) # vertices, root, N ports, 3*(20-N) edges
                f.write(struct.pack("<IBBBBBB",ix,t,mult,n,p,e,c)+l+r)
                used[t]+=1
                hist[NAMES[t]]+=1
            print(kind,dict(used),file=sys.stderr,flush=True)
    return dict(hist)


OUTPUT="m9_routes.json.gz"


def read_group(line):
    """Return a complete decorated graph and one source witness for each colour word."""
    head,tails,pairs,mask,seen,*w=line.split()
    route,attach,sign=head.split("_")
    table={}
    for k in range(16):
        if int(mask,16)>>k&1:
            h=int(w.pop(0))
            table[f"{k:04b}"]=[NAMES[(h>>2)&31],(h>>7)-1,(h>>1)&1,h&1]
    assert not w
    edges=[]
    for i in range(0,len(pairs),3):
        x=int(pairs[i:i+3],16)
        edges.append((x>>7,(x>>3)&15,x&7))
    return dict(route=route,attach=attach,sign=sign,tails=tails,edges=edges,
                mask=mask,seen=int(seen),cuts=table)


def inspect(records,stat):
    """Second check by crossing the decoded 20 edges for every stored word."""
    totals=Counter()
    split=Counter()
    raw=Counter()
    top=Counter()
    two=Counter()
    masks=Counter()
    inputs=Counter()
    for ln in stat.splitlines():
        term,*idx,num=ln.split()
        if term=="raw":
            j,route=idx
            inputs[NAMES[int(j)]]+=int(num)
            raw[route]+=int(num)
        elif term=="mask":
            masks[" ".join(idx)]+=int(num)
    tags={k:(5 if i<5 else 6 if i<11 else 7 if i<16 else 8) for i,k in enumerate(NAMES)}
    seen=0
    for line in records:
        obj=read_group(line)
        r,a,s=obj["route"],obj["attach"],obj["sign"]
        k=r+"_"+a
        totals[k]+=1
        h=obj["edges"]
        assert (len(h)==20 and all(0<=i<j<14 for i,j,c in h)
                and (2,3,6) in h and sum(c==7 for _,_,c in h)==1)
        bd=Counter(x for i,j,c in h for x in (i,j))
        assert bd[0]==bd[1]==2 and all(bd[i]==3 for i in range(2,14))
        assert sum(c==4 for i,j,c in h if 2 in (i,j))==2
        seen+=obj["seen"]
        sizes=0
        both=0
        markpos=0
        active=set()
        active_top=set()
        for w,wit in obj["cuts"].items():
            p,z,x,y=w
            colors="01"+p+str(1-int(p))+z+s+x+y+obj["tails"]
            cut=[c for i,j,c in h if colors[i]!=colors[j]]
            n=tags[wit[0]]
            assert n==len(cut) and cut.count(7)==cut.count(6)==cut.count(4)==1
            assert n-1-cut.count(5)==(5 if r[0]=="R" else 4)
            sizes|=1<<n
            markpos|=1<<int(p)
            frozen=(p+x if a=="D" else x) if r[1]=="A" else y if r[1]=="B" else ""
            active.add(frozen)
            if n==(8 if r[0]=="R" else 7):
                both|=1<<int(p)
                active_top.add(frozen)
        assert both and active_top==active
        masks[k+"_"+s+" "+obj["mask"]+f" {sizes:04x}"]-=1
        top[k]+=both==3
        two[k]+=markpos==3
        split[k]+=len(active)
    assert seen==2*sum(inputs.values()) and not any(masks.values())
    return {k:[raw[k],totals[k],split[k],two[k],top[k]] for k in sorted(totals)}


def pack(stat,lines,reference=None):
    from m9_routes_face import witnesses
    obj={"input":{},"theta_mult":{},"summary":{},"masks":{},"records":lines}
    for ln in stat.splitlines():
        t,*idx,num=ln.split()
        if t=="raw":
            j,key=idx
            obj["input"].setdefault(NAMES[int(j)],{})[key]=int(num)
        elif t=="weights":
            if int(idx[0]) in (8,9,10):
                obj["theta_mult"][NAMES[int(idx[0])]]=int(num)
        elif t=="face":
            continue
        else:
            assert t=="mask"
            obj["masks"][" ".join(idx)]=int(num)
    obj["domains"]=witnesses(stat,reference)
    obj["summary"]=inspect(lines,stat)
    obj["columns"]=["input","groups","fixed_active_groups","both_directions","both_at_max_n"]
    obj["tags"]=NAMES
    assert len(lines)==153834 and sum(rows[0] for rows in obj["summary"].values())==1626840
    assert sum(obj["theta_mult"].values())==3682368
    return obj


def compute(base=RESULTS,reference=None):
    base=Path(base)
    parent=ROOT/".tmp"/".tmp_n3lo_logs"
    parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(prefix="m9_routes_",dir=parent) as tmp:
        path=Path(tmp).resolve()
        exe=path/("m9_routes.exe" if os.name=="nt" else "m9_routes")
        env=os.environ.copy()
        env.update(TEMP=str(path),TMP=str(path),TMPDIR=str(path))
        hist=source(base,path/"in.bin")
        subprocess.run([os.environ.get("CXX","g++"),"-O3","-std=c++17",str(SOURCE),"-o",str(exe)],
                       cwd=path,env=env,check=True)
        stat=subprocess.check_output([str(exe),"in.bin","table.txt"],cwd=path,env=env,text=True)
        obj=pack(stat,(path/"table.txt").read_text(encoding="ascii").splitlines(),reference)
        assert hist=={k:sum(x.values()) for k,x in obj["input"].items()}
        return obj


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--base",type=Path,default=RESULTS)
    cli.add_argument("--out",type=Path,default=RESULTS)
    cli.add_argument("--check",action="store_true")
    cli.add_argument("--group",type=int,help="Read one zero-based group from the saved result.")
    args=cli.parse_args()
    if args.group is not None:
        row=read_result(OUTPUT,args.out)["records"][args.group]
        print(json.dumps(read_group(row),indent=2))
    else:
        old=read_result(OUTPUT,args.out) if args.check else None
        obj=compute(args.base,old["domains"]["proof"] if old else None)
        if args.check:
            assert digest(obj)==digest(old)
        else:
            save_result(OUTPUT,obj,args.out)
        print(obj["columns"])
        for key,row in obj["summary"].items():
            print(key,*row)
        print(digest(obj))
