"""Optional subdivision of the common orbit after its second or third axis."""
import gzip,json,os,shutil
from pathlib import Path
from hashlib import sha256
import v20rthree_zero as Z

folder=Z.R.results.parent/"build"/"v20rthree_joint_checkpoint"


def filenames(col):
    return folder/f"v20rthree_stage_58_0_{col}.json.gz",folder/f"v20rthree_joint_{col}.json"


def publish(T,col,stage):
    h=T["partial"]["axis_state"]
    left=col==1 and h["node"]=="r0"
    if h["node"]!="r" and not left:
        return
    with gzip.open(stage,"rb")as f:
        history,profile,nr,nk,count=json.loads(f.readline())
    if len(history)not in (2,3) or (left and len(history)!=3):
        return
    assert [t[1]for t in profile]==[3,3,4][:len(history)]and profile[-1][2]==nk
    file,record=(folder/"v20rthree_stage_left.json.gz",folder/"v20rthree_left.json")if left else filenames(col)
    folder.mkdir(exist_ok=True)
    tmp=file.with_suffix(".part")
    shutil.copyfile(stage,tmp)
    assert sha256(tmp.read_bytes()).hexdigest()==h["hash"]
    os.replace(tmp,file)
    Z.save(record,T)


def base(T,col,node):
    if node=="r":
        return None
    c=str(col)
    part=T["partial"]
    basis=part.setdefault("basis",{})
    if part["leaves"].get(c) and c not in basis:
        return None
    file,record=filenames(col)
    if not file.exists()or not record.exists():
        return None
    source=folder.parent/f"v20rthree_cache_58_0_{col}.json.gz"
    if not source.exists()or sha256(source.read_bytes()).hexdigest()!=part.get("cache",{}).get(c):
        return None
    old=json.loads(record.read_bytes())["partial"]
    if old.get("cache",{}).get(c)!=part.get("cache",{}).get(c):
        return None
    h=old["axis_state"]
    if h["col"]!=col or h["node"]!="r" or h["hash"]!=sha256(file.read_bytes()).hexdigest():
        return None
    with gzip.open(file,"rb")as f:
        history,profile,nr,nk,count=json.loads(f.readline())
    assert len(history)in(2,3)and [t[1]for t in profile]==[3,3,4][:len(history)]and profile[-1][2]==nk
    entry=dict(axes=len(history),total=count,sha256=h["hash"],audit=h["audit"])
    assert basis.setdefault(c,entry)==entry
    return file,entry


def reset_missing(T):
    """All contributions of 58 form a single branch. If its optional
    intermediate cache is lost, replay only an unfinished affected colour."""
    part=T.get("partial",{})
    for c,x in list(part.get("basis",{}).items()):
        if int(c)in part["done"]:
            continue
        if base(T,int(c),"r0")is not None:
            continue
        folder.mkdir(exist_ok=True)
        Z.save(folder/f"v20rthree_interrupted_{c}.json",T)
        assert not T["branches"] and T["key"]==58
        part["basis"].pop(c)
        part["leaves"][c]=[]
        part["isolated"]=[h for h in part.get("isolated",[])if h["col"]!=int(c)]
        if part.get("axis_state",{}).get("col")==int(c):
            part.pop("axis_state")
        T["b"].pop(c,None)
        Z.save(Z.path(58),T)


def left_half(T,node):
    """Recover the FFA left half only when both child slices remain disjoint."""
    if not node.startswith("r0")or len(node)<=2:
        return None
    from v20rthree_isolate import interval
    file=folder/"v20rthree_stage_left.json.gz"
    record=folder/"v20rthree_left.json"
    done=T["partial"].get("isolated",[])
    if any(t["node"].startswith("r0")and not t.get("nested")for t in done):
        return None
    if not file.exists()or not record.exists():
        return None
    old=json.loads(record.read_bytes())["partial"]
    if old["cache"]["1"]!=T["partial"]["cache"]["1"]:
        return None
    h=old["axis_state"]
    assert h["col"]==1 and h["node"]=="r0" and h["hash"]==sha256(file.read_bytes()).hexdigest()
    with gzip.open(file,"rb")as f:
        hist,profile,nr,nk,n=json.loads(f.readline())
    assert len(hist)==3
    span=interval("r"+node[2:],n)
    return (file,span),dict(root="r0",axes=3,digest=h["hash"],total=n,span=span)
