"""Optional independent single-colour jobs for the last shared branch on Windows."""
from contextlib import contextmanager
from pathlib import Path
from hashlib import sha256
import json,os,sys,time
import v20rthree_zero as Z

folder=Z.R.results.parent/"build"


def names(c):
    stem=folder/f"v20rthree_colour_58_{c}"
    return stem.with_suffix(".json"),stem.with_suffix(".lock")


@contextmanager
def locked(p):
    import msvcrt
    with p.open("a+b")as f:
        if not f.tell():
            f.write(b"0")
            f.flush()
        f.seek(0)
        while True:
            try:
                msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
                break
            except OSError:
                time.sleep(3)
        try:
            yield
        finally:
            f.seek(0)
            msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)


def merge(T,part,c,colors):
    p,lock=names(c)
    if not lock.exists():
        return False
    with locked(lock):
        if not p.exists():
            return False
        O=json.loads(p.read_bytes())
    if not O.get("complete"):
        return False
    if O.get("source_sha256"):
        assert O["source_sha256"]==sha256((Z.R.results/"v20_RR.jsonl.gz").read_bytes()).hexdigest()
    assert T["shared"]==O["shared"] and T["members"]==O["members"]
    assert set(O["b"])=={str(c)} and len(O["branches"])==1
    assert not T["branches"] and not part.get("leaves",{}).get(str(c))
    branch=O["branches"][0]
    assert all(i["col"]==c for i in branch["isolated"])
    T["b"][str(c)]=O["b"][str(c)]
    T["seconds"]=round(T["seconds"]+O["seconds"],3)
    part["done"].append(c)
    part["profile"].extend(branch["profile"])
    part.setdefault("isolated",[]).extend(branch["isolated"])
    part.setdefault("leaves",{})[str(c)]=[h["node"]for h in branch["isolated"]]
    if set(part["done"])==set(colors):
        branch.update(profile=part["profile"],isolated=part["isolated"],relations=part.get("relations",{}))
        T["branches"].append(branch)
        del T["partial"]
        T["complete"]=True
    Z.save(Z.path(58),T)
    print("independent colour checkpoint",c,T["complete"],flush=True)
    return True


def run(c):
    assert c in (1,6)
    os.environ["V20RTHREE_COLOUR"]=str(c)
    p,lock=names(c)
    from v20rthree_isolate import run as isolate
    with locked(lock):
        assert Z.path(58)==p
        isolate(58)


if __name__=="__main__":
    run(int(sys.argv[1]))
