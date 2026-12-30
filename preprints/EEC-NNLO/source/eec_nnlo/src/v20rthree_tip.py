"""Optional parallel processing of the right half of the shared FFA numerator."""
import json,os,sys,subprocess
from pathlib import Path
from hashlib import sha256
import sympy as sy
from v20rthree_colour import folder,names,locked,Z

target=folder/"v20rthree_tip_58_1.json"
lock=target.with_suffix(".lock")
stage=folder/"v20rthree_stage_58_0_1_tip.json.gz"


def covers(T,left,right):
    from v20rthree_isolate import interval
    U=T["partial"]
    data=U.get("isolated",[])
    if not data or not all(t["col"]==1 and "split_at"not in t for t in data):
        return False
    n,={t["total"]for t in data}
    spans=sorted(interval(t["node"],n)for t in data)
    return spans[0][0]==n*left//2 and spans[-1][1]==n*right//2 and all(
        a[1]==b[0]for a,b in zip(spans,spans[1:]))


def merge_tip(T,U):
    if not lock.exists():
        return False
    with locked(lock):
        if not target.exists():
            return False
        V=json.loads(target.read_bytes())
    if not covers(V,1,2):
        return False
    assert covers(T,0,1)
    W=V["partial"]
    assert T["members"]==V["members"] and T["shared"]==V["shared"]
    assert U["cache"]["1"]==W["cache"]["1"]
    assert T["source_sha256"]==V["source_sha256"]
    assert not T["branches"] and not V["branches"]
    U["isolated"].extend(W["isolated"])
    U["profile"].extend(W["profile"])
    assert covers(T,0,2)
    A,B=T["b"]["1"],V["b"]["1"]
    for k,p in B.items():
        A[k]=str(sy.expand(sy.sympify(A.get(k,"0"))+sy.sympify(p)))
    T["seconds"]=round(T["seconds"]+V["seconds"],3)
    t=U["isolated"][-1]
    T["branches"]=[dict(knots=[],order=[4,2,5,3,0,1],shifts=t["shifts"],profile=U["profile"],
                        stats=t["stats"],isolated=U["isolated"],relations={},
                        chart=t["chart"],roots=t["roots"],audit=t["audit"])]
    del T["partial"]
    T["complete"]=True
    Z.save(Z.path(58),T)
    print("combined independent FFA intervals",len(U["isolated"]),flush=True)
    return True


def run():
    os.environ.update(V20RTHREE_COLOUR="1",V20RTHREE_TIP="1")
    assert Z.path(58)==target
    def submit(node):
        t=json.loads(target.read_bytes())
        if any(node.startswith(v)for v in t["partial"]["leaves"]["1"]):
            return
        h=t["partial"].get("axis_state",{})
        resume=h.get("node")==node and stage.exists() and sha256(stage.read_bytes()).hexdigest()==h["hash"]
        cmd=[sys.executable,str(Path(__file__).with_name("v20rthree_isolate.py")),"58","0","1",node]
        p=subprocess.run(cmd+["resume"if resume else "stream"])
        while p.returncode==72:
            p=subprocess.run(cmd+["resume"])
        if p.returncode==71:
            submit(node+"0")
            submit(node+"1")
        else:
            p.check_returncode()
    with locked(lock):
        if not target.exists():
            T=json.loads(names(1)[0].read_bytes())
            assert not T["complete"]and not T["branches"] and "1" in T["partial"]["cache"]
            T["partial"]=dict(cache=T["partial"]["cache"],profile=[],done=[],leaves={"1":[]})
            T["seconds"]=0.
            T["b"]={}
            T["source_sha256"]=sha256((Z.R.results/"v20_RR.jsonl.gz").read_bytes()).hexdigest()
            Z.save(target,T)
        submit("r1")
        assert covers(json.loads(target.read_bytes()),1,2)


if __name__=="__main__":
    run()
