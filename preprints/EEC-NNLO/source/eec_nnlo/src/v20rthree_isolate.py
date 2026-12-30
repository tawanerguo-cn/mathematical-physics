"""One orbit branch and one colour per process, for memory-constrained transfers."""
import gc,gzip,json,os,subprocess,sys,time
from hashlib import sha256
from pathlib import Path
import sympy as sy
import v20rthree_zero as Z
from v20rthree_adj import plan_paths,audit,planned
from v20rthree_push import cached_branch,fast_step
from v20rthree_joint import strip


def jobs(key):
    if key==58:
        from v20rthree_shared import source
        separate,meta,full=source()
        raw={key:full}
    else:
        raw,meta=Z.prepare([key])
    plan=Z.orbits()[key]
    table=Z.current(key)
    if not table:
        table=dict(schema=3,key=key,seed=plan["seed"],members=meta[key],
                   branches=[],b={},complete=False,seconds=0.)
    paths=plan_paths(key,table)
    colors=sorted({c for L in raw[key].values()for c,j,m,a,b in L})
    if key==58 and os.environ.get("V20RTHREE_COLOUR"):
        c=int(os.environ["V20RTHREE_COLOUR"])
        assert c in (1,6)and c in colors
        digest=sha256((Z.R.results/"v20_RR.jsonl.gz").read_bytes()).hexdigest()
        assert table.setdefault("source_sha256",digest)==digest
        colors=[c]
    return raw[key],table,paths,colors


def dependencies(raw):
    """Exact source relations over Q, before taking any moments or limits."""
    terms=Z.defaultdict(Z.Counter)
    for e,L in raw.items():
        for c,j,m,p,q in L:
            terms[c][e,j,m]+=Z.Q(p,q)
    pivots=[]
    result={}
    for c,H in sorted(terms.items()):
        U={k:t for k,t in H.items()if t}
        rep=Z.Counter({c:Z.Q(1)})
        for k,v,V in pivots:
            if k not in U:
                continue
            a=U[k]/v[k]
            for j,t in v.items():
                u=U.get(j,0)-t*a
                if u:
                    U[j]=u
                else:
                    U.pop(j,None)
            for j,t in V.items():
                rep[j]-=t*a
        if U:
            pivots.append((min(U),U,rep))
        else:
            result[c]={j:-a for j,a in rep.items()if a and j!=c}
    return result


def dump(path,e,stats,s,S):
    """Discardable copy of this colour's exact input. A missing cache is
    regenerated before subdividing. Completed leaves live in results/."""
    with gzip.open(path,"wt",encoding="ascii",compresslevel=1)as f:
        print(json.dumps([e,stats,s,len(S)]),file=f)
        for k,v in sorted(S.items()):
            print(json.dumps([k,list(map(str,v.coeffs()))],separators=(",",":")),file=f)


def interval(node,n):
    h=int(node[1:] or "0",2)
    d=1<<(len(node)-1)
    return h*n//d,(h+1)*n//d


def load(path,node,header=False):
    with gzip.open(path,"rt",encoding="ascii")as f:
        e,stats,s,n=json.loads(f.readline())
        a,b=interval(node,n)
        X={}
        if header:
            return tuple(e),stats,s,n,X
        for i,line in enumerate(f):
            if i>=b:
                break
            if i>=a:
                k,v=json.loads(line)
                X[tuple(k)]=Z.P(list(map(Z.Q,v)))
        assert len(X)==b-a
    return tuple(e),stats,s,n,X


def one(key,num,col,node="r",mode="plain"):
    raw,T,branches,colors=jobs(key)
    if len(T["branches"])>num:
        return
    assert len(T["branches"])==num
    part=T.setdefault("partial",dict(done=[],profile=[]))
    if col in part["done"]:
        return
    if key==58 and col in (1,6) and node=="r" and not os.environ.get("V20RTHREE_COLOUR"):
        from v20rthree_colour import merge
        if merge(T,part,col,colors):
            return
    if key==58 and col==1 and node=="r1" and os.environ.get("V20RTHREE_COLOUR")=="1" and not os.environ.get("V20RTHREE_TIP"):
        from v20rthree_tip import merge_tip
        if merge_tip(T,part):
            return
    relation=dependencies(raw).get(col)
    if relation is not None and set(relation)<=set(part["done"]):
        # The identity holds separately for every current and previous
        # branch. Replace the cumulative value, including any partial run.
        b=Z.Counter()
        for c,r in relation.items():
            for d,x in T["b"].get(str(c),{}).items():
                b[d]+=sy.Rational(str(r))*sy.sympify(x)
        T["b"][str(col)]={d:str(sy.expand(x))for d,x in b.items()if sy.expand(x)}
        part.setdefault("relations",{})[str(col)]={str(c):str(r)for c,r in relation.items()}
        part["done"].append(col)
        part["isolated"]=[h for h in part.get("isolated",[])if h["col"]!=col]
        if set(part["done"])==set(colors):
            branch=branches[num]
            order=Z.choose_order(key,branch)
            extra={}
            if "pair" in branch:
                extra=dict(pair=branch["pair"],endpoint=branch["endpoint"])
            if key==23:
                order=tuple(i for i in order if i!=4)
                extra["decoupled"]=True
            if any(h.get("chart")for h in part["isolated"]):
                from v20rthree_chart import normalize
                e=tuple(t for t in next(iter(raw))if t!=3)
                _,_,order,cmeta=normalize(key,branch,e,{})
                extra.update(cmeta)
            T["branches"].append(dict(knots=branch.get("knots",()),order=order,
                    shifts=max((t["shifts"]for t in part["isolated"]),default=0),
                    profile=part["profile"],stats=[],isolated=part["isolated"],
                    relations=part["relations"],**extra))
            del T["partial"]
            T["complete"]=len(T["branches"])==len(branches)
        Z.save(Z.path(key),T)
        print("source relation checkpoint",key,num,col,relation,T["complete"],flush=True)
        return
    leaves=part.setdefault("leaves",{}).setdefault(str(col),[])
    if node=="r" and str(col) in part.get("basis",{}):
        raise SystemExit(71)
    advance=part.get("axis_state",{})
    if advance.get("col")==col and advance["node"]!=node and advance["node"].startswith(node):
        raise SystemExit(71)
    if any(node.startswith(v)for v in leaves):
        return
    if any(v.startswith(node)for v in leaves):
        raise SystemExit(71)
    start=time.monotonic()
    Z.R.ctx.cap=18
    branch=branches[num]
    path=Z.R.results.parent/"build"/f"v20rthree_cache_{key}_{num}_{col}.json.gz"
    digest=part.get("cache",{}).get(str(col))
    from_disk=(node!="r" or mode=="resume") and path.exists() and sha256(path.read_bytes()).hexdigest()==digest
    header=from_disk and mode=="resume" and "audit" in part.get("axis_state",{})
    anchor=None
    if key==58 and from_disk and node!="r":
        from v20rthree_slices import base
        anchor=base(T,col,node)
    if str(col) in part.get("basis",{}):
        assert anchor is not None
    if from_disk:
        e,stats,s,n,X=load(path,node,header or bool(anchor))
        obj=planned(e,branch)
        D=obj.D
        fused=bool(branch.get("knots") and obj.fused)
        S={col:X}
    elif key==58 and "shared" in T:
        from v20rthree_shared import combined,group
        records={i:{t:raw[t]for t,p in Z.orbits()[i]["members"].values()}for i in group}
        e,D,S,s,order,fused,stats=combined(records,col)
        n=len(S.get(col,{}))
        print("combined 58/131/159",col,[t["normalized"]for t in stats],n,flush=True)
        del records
    else:
        subset={e:[t for t in L if t[0]==col]for e,L in raw.items()}
        inputs=Z.create_polys(subset)
        del subset
        e=next(iter(inputs))
        D,S,s,order,fused,stats=cached_branch(inputs,branch)
        del inputs
        n=len(S.get(col,{}))
    del raw
    order=Z.choose_order(key,branch)
    extra={}
    if "pair" in branch:
        extra=dict(pair=branch["pair"],endpoint=branch["endpoint"])
    if key==23:
        if from_disk:
            D,_,s,order,fused=strip(D,{},s,order,fused)
        else:
            D,S,s,order,fused=strip(D,S,s,order,fused)
            n=len(S.get(col,{}))
        extra=dict(decoupled=True,audit=audit(D,S,order))
    if key in (11,55,58,105,106,131,155) or (key==159 and tuple(branch.get("knots",()))==(13,23)):
        from v20rthree_chart import normalize
        converted=from_disk or (key==58 and "shared" in T)
        D,V,order,chart=normalize(key,branch,e,{} if converted else S)
        if not converted:
            S=V
            n=len(S.get(col,{}))
        extra.update(chart)
        extra["audit"]=audit(D,S,order)
    elif "pair" in branch:
        extra["audit"]=audit(D,S,order)
    if header:
        extra["audit"]=part["axis_state"]["audit"]
    precomputed=None
    if anchor:
        file,info=anchor
        extra.update(source_total=n,split_at=info["axes"],basis_sha256=info["sha256"],audit=info["audit"])
        n=info["total"]
        precomputed=(file,interval(node,n))
    elif key==58 and col==1 and from_disk:
        from v20rthree_slices import left_half
        nested=left_half(T,node)
        if nested:
            precomputed,extra["nested"]=nested
    if not from_disk and node!="r":
        dump(path,e,stats,s,S.get(col,{}))
        part.setdefault("cache",{})[str(col)]=sha256(path.read_bytes()).hexdigest()
        _,_,_,n,X=load(path,node)
        S={col:X}
    gc.collect()
    first,last=interval(node,n)
    print("isolated",key,num,col,node,last-first,Z.F._process.memory_info().rss//1048576,flush=True)
    assert set(S)<={col}
    split=False
    try:
        if mode=="plain":
            V,profile=Z.F.runbranch(D,S,s,order,fused,True,fast_step)
        else:
            from v20rthree_stage import single
            stage=path.with_name(f"v20rthree_stage_{key}_{num}_{col}.json.gz")
            tail=None
            if os.environ.get("V20RTHREE_TIP"):
                stage=path.with_name("v20rthree_stage_58_0_1_tip.json.gz")
                if mode=="resume" and node=="r1":
                    from v20rthree_tail import run as tail_run
                    tail=tail_run(s)
            companion=None
            if node=="r01" and "nested" in extra and mode!="resume":
                from v20rthree_left import read
                companion=read(extra["nested"],s)
            if companion is not None:
                V,profile=companion
            elif tail is not None:
                V,profile,report=tail
                extra["tail"]=report
            else:
                V,profile=single(D,S,s,order,fused,col,stage,mode=="resume",precomputed=precomputed)
    except SystemExit as ex:
        if ex.code!=72:
            raise
        if node=="r" and not from_disk:
            dump(path,e,stats,s,S[col])
            part.setdefault("cache",{})[str(col)]=sha256(path.read_bytes()).hexdigest()
        part["axis_state"]=dict(col=col,node=node,hash=sha256(stage.read_bytes()).hexdigest())
        if "audit" in extra:
            part["axis_state"]["audit"]=extra["audit"]
        if key==58:
            from v20rthree_slices import publish
            publish(T,col,stage)
        T["seconds"]=round(T["seconds"]+time.monotonic()-start,3)
        Z.save(Z.path(key),T)
        raise
    except Z.F.DenseStage as err:
        print("isolated subdivision",key,num,col,node,err,flush=True)
        if last-first<=1:
            raise
        split=True
    if split:
        gc.collect()
        part.pop("axis_state",None)
        if node=="r" and not from_disk:
            dump(path,e,stats,s,S[col])
            part.setdefault("cache",{})[str(col)]=sha256(path.read_bytes()).hexdigest()
        Z.save(Z.path(key),T)
        raise SystemExit(71)
    part.pop("axis_state",None)
    dest=T["b"].setdefault(str(col),{})
    for j,q in V.get(col,{}).items():
        dest[str(j)]=str(sy.expand(q+sy.sympify(dest.get(str(j),"0"))))
    leaves.append(node)
    assert all(not t.startswith(q) for t in leaves for q in leaves if t!=q)
    covered=sum(b-a for a,b in (interval(t,n)for t in leaves))
    if covered==n:
        part["done"].append(col)
    part["profile"].extend(profile)
    part.setdefault("isolated",[]).append(dict(col=col,node=node,total=n,shifts=s,stats=stats,**extra))
    if set(part["done"])==set(colors):
        T["branches"].append(dict(knots=branch.get("knots",()),order=order,
                                  shifts=s,profile=part["profile"],stats=stats,relations=part.get("relations",{}),
                                  isolated=part["isolated"],**extra))
        del T["partial"]
        T["complete"]=len(T["branches"])==len(branches)
    T["seconds"]=round(T["seconds"]+time.monotonic()-start,3)
    Z.save(Z.path(key),T)
    print("isolated checkpoint",key,num,col,T["seconds"],T["complete"],flush=True)


def run(key):
    raw,t,branches,cols=jobs(key)
    del raw
    if key==58:
        from v20rthree_slices import reset_missing
        reset_missing(t)
    for num in range(len(t["branches"]),len(branches)):
        done=t.get("partial",{}).get("done",[]) if num==len(t["branches"]) else []
        for col in cols:
            if col not in done:
                def submit(node):
                    cmd=[sys.executable,str(Path(__file__).resolve()),str(key),str(num),str(col),node]
                    stage=Z.R.results.parent/"build"/f"v20rthree_stage_{key}_{num}_{col}.json.gz"
                    h=(Z.current(key)or {}).get("partial",{}).get("axis_state",{})
                    loaded=(h.get("col")==col and h.get("node")==node and stage.exists()
                            and sha256(stage.read_bytes()).hexdigest()==h["hash"])
                    p=subprocess.run(cmd+["resume" if loaded else "stream"])
                    while p.returncode==72:
                        p=subprocess.run(cmd+["resume"])
                    if p.returncode==71:
                        submit(node+"0")
                        submit(node+"1")
                    else:
                        p.check_returncode()
                submit("r")
    assert Z.current(key)["complete"]


if __name__=="__main__":
    if len(sys.argv) in (4,5,6):
        one(*map(int,sys.argv[1:4]),*sys.argv[4:])
    else:
        run(int(sys.argv[1]))
