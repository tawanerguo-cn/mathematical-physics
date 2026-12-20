"""Disjoint post-axis-three slices for the last shared colour interval.
Only reuse a CPU slot after its preceding complete interval has been frozen.
"""
import gzip,json,sys,time,subprocess
from pathlib import Path
from hashlib import sha256
import sympy as sy
import v20rthree_zero as Z

folder=Z.R.results.parent/"build"
src=folder/"v20rthree_stage_58_0_1_tip.json.gz"


def available():
    from v20rthree_tip import covers
    main=Z.R.results/"v20rthree_zero_058.json"
    left=folder/"v20rthree_colour_58_1.json"
    n=1
    if main.exists()and 0 in json.loads(main.read_bytes()).get("partial",{}).get("done",[]):
        n+=1
    if left.exists():
        obj=json.loads(left.read_bytes())
        if "partial"in obj and covers(obj,0,1):
            n+=1
        elif not obj.get("partial",{}).get("leaves",{}).get("1"):
            from v20rthree_left import lock,locked
            if lock.exists():
                with locked(lock):
                    pass
    return n


def infile(i,j,digest):
    return folder/f"v20rthree_tail_{digest[:10]}_{i}_{j}.json"


def worker(i,j,s,digest,resume):
    from v20rthree_chart import normalize
    from v20rthree_stage import single
    Z.R.ctx.cap=18
    assert sha256(src.read_bytes()).hexdigest()==digest
    goal=infile(i,j,digest)
    temp=goal.with_suffix(".json.gz")
    D,_,order,m=normalize(58,Z.orbits()[58]["paths"][0],(5,7,13,23,29),{})
    val,profile=single(D,{1:{}},s,order,False,1,path=temp,resume=resume,
                       precomputed=(src,(i,j)))
    b={str(k):str(v)for k,v in val.get(1,{}).items()}
    Z.save(goal,dict(digest=digest,i=i,j=j,s=s,b=b,profile=profile))
    print("completed tail slice",i,j,flush=True)


def run(s):
    with gzip.open(src,"rb")as f:
        history,profile,nr,nk,count=json.loads(f.readline())
    if len(history)!=3 or count<45000:
        return None
    n=available()
    if n==1:
        return None
    assert nk==profile[-1][2] and nr==7+s-sum(t[0]for t in history)
    digest=sha256(src.read_bytes()).hexdigest()
    intervals=[(k*count//n,(k+1)*count//n)for k in range(n)]
    def command(i,j,resume):
        return [sys.executable,str(Path(__file__).resolve()),str(i),str(j),str(s),digest,str(int(resume))]
    jobs={}
    print("tail ranges",intervals,digest[:10],flush=True)
    failed=False
    for i,j in intervals:
        if not infile(i,j,digest).exists():
            jobs[i,j]=subprocess.Popen(command(i,j,False))
    while jobs:
        for (i,j),p in list(jobs.items()):
            status=p.poll()
            if status is None:
                continue
            if status==72:
                jobs[i,j]=subprocess.Popen(command(i,j,True))
            else:
                failed=failed or bool(status)
                del jobs[i,j]
        if jobs:
            time.sleep(1)
    if failed:
        print("falling back to a single tail",flush=True)
        return None
    b=Z.Counter()
    allrows=[]
    for i,j in intervals:
        t=json.loads(infile(i,j,digest).read_bytes())
        assert [t["i"],t["j"],t["s"],t["digest"]]==[i,j,s,digest]
        assert t["profile"][:3]==profile
        allrows.extend(t["profile"])
        for k,x in t["b"].items():
            b[int(k)]+=sy.sympify(x)
    return {1:{k:sy.expand(v)for k,v in b.items()}},allrows,dict(axes=3,digest=digest,total=count,intervals=intervals)


if __name__=="__main__":
    worker(*map(int,sys.argv[1:4]),sys.argv[4],bool(int(sys.argv[5])))
