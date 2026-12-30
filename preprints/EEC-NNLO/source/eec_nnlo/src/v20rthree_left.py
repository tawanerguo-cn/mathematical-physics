"""Reuse an idle slot for the second post-third-axis slice of FFA's left half."""
import gzip,json,subprocess,sys
from hashlib import sha256
from pathlib import Path
import sympy as sy
from v20rthree_colour import locked
from v20rthree_slices import folder
import v20rthree_tail as tail

stage=folder/"v20rthree_stage_left.json.gz"
lock=folder/"v20rthree_left_half.lock"


def parameters():
    with gzip.open(stage,"rb")as f:
        history,profile,nr,nk,n=json.loads(f.readline())
    assert len(history)==3
    s=nr+sum(x[0]for x in history)-7
    digest=sha256(stage.read_bytes()).hexdigest()
    return n//2,n,s,digest


def read(meta,s):
    if not lock.exists():
        return None
    with locked(lock):
        a,b=meta["span"]
        p=tail.infile(a,b,meta["digest"])
        if not p.exists():
            return None
        obj=json.loads(p.read_bytes())
    assert (a,b,s,meta["digest"])==(obj["i"],obj["j"],obj["s"],obj["digest"])
    return {1:{int(j):sy.sympify(x)for j,x in obj["b"].items()}},obj["profile"]


def run():
    with locked(lock):
        a,b,s,h=parameters()
        cmd=[sys.executable,str(Path(__file__).resolve())]
        state=0
        while not tail.infile(a,b,h).exists():
            run=subprocess.run(cmd+[str(state)])
            if run.returncode!=72:
                run.check_returncode()
                break
            state=1
        assert tail.infile(a,b,h).exists()


if __name__=="__main__":
    if len(sys.argv)>1:
        tail.src=stage
        tail.worker(*parameters(),bool(int(sys.argv[1])))
    else:
        run()
