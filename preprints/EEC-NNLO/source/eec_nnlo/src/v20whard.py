"""All-p degree and residue certificates for the six-weight RR m=1 charts."""
from collections import Counter
from hashlib import sha256
from itertools import chain,combinations,product
from pathlib import Path
import gzip,json
from flint import fmpz_mpoly_ctx as Context,fmpz_mat
from v20rfseven_guard import install

root=Path(__file__).resolve().parents[1]
results=root/"results"
source=results/"v20_RR.jsonl.gz"
plan=results/"v20rhardall_bound.json"
target=results/"v20whard.json"
R=Context.get(("x","y"))
one=R.constant(1)
zero=R.constant(0)
legs=(2,3,4)
pairs=tuple(combinations(legs,2))


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def store(path,doc):
    tmp=path.with_suffix(".part")
    tmp.write_text(json.dumps(doc,separators=(",",":"),ensure_ascii=False)+"\n",encoding="utf-8")
    tmp.replace(path)


def det(M):
    if len(M)==1:
        return M[0][0]
    return sum(((-1)**j*u*det([r[:j]+r[j+1:]for r in M[1:]])
                for j,u in enumerate(M[0])if u),zero)


def minor(M,rows,cols):
    return det([[M[i][j]for j in cols]for i in rows])


def bits(i):
    return (i&28).bit_count()


def identify(e,b):
    """Unscaled mass variables. Label 0 denotes the pooled joint singleton."""
    reduced=set(e)-{3}
    m=b["method"]
    if m=="folded":
        assert not any(bits(t)==3 for t in reduced)
        ids=list(b["knots"])
        assert len(ids)==2 and all(bits(i)==2 for i in ids) and ids[0]&28!=ids[1]&28
        assert len(b["order"])==4+int(b["fused"])
        return ids
    assert m in ("ordinary","paired")
    reduced-=set(chain.from_iterable(b.get("pairs",[])))
    reduced.update(b.get("chosen",[]))
    ids=sorted(i for i in reduced if bits(i)>=2)
    if any(bits(i)==1 and i&3==3 for i in reduced):
        ids.append(0)
    assert len(b["order"])==len(ids)+2
    return ids


def data(ids,gauge):
    variables=iter(R.gens())
    r={i:one if gauge==i else next(variables)for i in legs}
    def mass(m):
        return sum((r[i]for i in legs if m>>i&1),zero)
    A,B=([one if not m else mass(m) if m>>a&1 else zero for m in ids]for a in (0,1))
    W=[[int(m>>i&m>>j&1)for m in ids]for i,j in pairs]
    return list(r.values()),A,B,W


def apply(W,v):
    return [sum((n*x for n,x in zip(row,v,strict=True)),zero)for row in W]


def quad(r,u):
    x,y,z=u
    return r[0]*x*y+r[1]*x*z+r[2]*y*z


def conic(r,u,v,s):
    a,c,f=(quad(r,p)for p in (u,v,s))
    def mixed(p,q):
        return quad(r,[i+j for i,j in zip(p,q)])-quad(r,p)-quad(r,q)
    b,d,e=mixed(u,v),mixed(u,s),mixed(v,s)
    disc=b*b-4*a*c
    minor3=det([[2*a,b,d],[b,2*c,e],[d,e,2*f]])
    kind=("smooth"if minor3 else "node")if disc else ("rank_one"if a or b or c else "linear")
    return dict(quad=[str(t)for t in (a,b,c,d,e,f)],discriminant=str(disc),center_test=str(minor3),conic=kind)


def classify(ids,gauge,folded):
    r,A,B,W=data(ids,gauge)
    rank=fmpz_mat(W).rank()
    info=dict(mass_ids=ids,rank_W=rank)
    if folded:
        assert len(ids)==rank==2
        info.update(rule="folded_two")
        info.update(conic(r,[row[0]for row in W],[row[1]for row in W],[one]*3))
        assert info["conic"]in("node","smooth")
        return info
    assert len(ids)==4
    allrows=[*W,A,B]
    full=next(((rows,m)for rows in combinations(range(5),4)if (m:=minor(allrows,rows,range(4)))),None)
    if not full:
        return dict(info,rule="translation")
    assert rank in(2,3)
    info.update(nonzero_minor=[full[0],str(full[1])])
    pivot=next(((i,j,t)for i,j in combinations(range(4),2)
               if(t:=A[i]*B[j]-A[j]*B[i])),None)
    if pivot is None:
        assert rank==3
        return dict(info,rule="cone")
    i,j,t=pivot
    def tangent(q):
        u=[zero]*4
        u[q]=t
        u[i]=A[j]*B[q]-B[j]*A[q]
        u[j]=B[i]*A[q]-A[i]*B[q]
        assert apply([A,B],u)==[zero,zero]
        return apply(W,u)
    u,v=[tangent(q)for q in range(4)if q not in (i,j)]
    total=sum(r,zero)
    origin=[zero]*4
    origin[i]=total*(A[j]-B[j])
    origin[j]=total*(B[i]-A[i])
    assert apply([A,B],origin)==[-total*t,-total*t]
    z=[t+x for x in apply(W,origin)]
    info.update(rule="two_linear"if rank==2 else "cone_linear",pivot=[i,j,str(t)])
    info.update(conic(r,u,v,z))
    return info


def check_partition(row):
    e=row["masks"]
    k=e.count(3)
    B=row["branches"]
    assert len(set(t["method"]for t in B))==1
    if B[0]["method"]=="folded":
        cols=sorted(t for t in set(e)if bits(t)==2)
        groups=[[t for t in cols if t&28==i]for i in sorted({t&28 for t in cols})]
        assert len(groups)==2 and min(map(len,groups))>=2
        assert sorted(tuple(b["knots"])for b in B)==list(product(*groups))
        for b in B:
            fused=any(bits(t)==1 and t&3==3 for t in e)
            for i,L in zip(b["knots"],groups):
                for j in L:
                    u=(i&1)-(j&1)
                    v=(i&2)-(j&2)
                    assert u*v>=0
                    fused|=bool(u*v)
            assert b["fused"]==fused and b["gamma_poles_max"]==2-int(fused)
        return
    joints=B[0].get("pairs",[])
    assert all(b.get("pairs",[])==joints for b in B)
    assert len(set(chain.from_iterable(joints)))==2*len(joints)
    assert sorted(tuple(b.get("chosen",[]))for b in B)==list(product(*joints))
    for u,v in joints:
        assert u<v and u in e and v in e and (u^v)in(1,2) and bits(u)>=2
    for bit in (1,2):
        budget=sum(bits(t)==1 and t&3==bit for t in e)
        budget+=sum(e.count(i)+e.count(j)-1 for i,j in joints if i^j==bit)
        assert budget<3-k
    assert all(b["gamma_poles_max"]==0 for b in B)


def certify():
    P=json.loads(plan.read_bytes())
    assert digest(source)==P["inputs"][source.name]
    counts=Counter()
    classes=Counter()
    bound=Counter()
    traces=Counter()
    rows=[]
    with gzip.open(source,"rt",encoding="utf8")as f:
        for index,(line,row)in enumerate(zip(f,P["groups"],strict=True)):
            e,L=json.loads(line)
            k=e.count(3)
            assert row["id"]==index and row["masks"]==e and k==row["k"] and 0<=k<=2
            assert len(L)==row["records"]
            a=Counter()
            for c,j,m,p,q in L:
                assert j>=0 and len(m)==10 and sum(map(int,m))==len(e)-2 and q
                a[c,int(m[0])]+=1
                traces[j]+=1
            assert row["count_c_m01"]==[[c,j,n]for(c,j),n in sorted(a.items())]
            check_partition(row)
            report=[]
            for b in row["branches"]:
                ids=identify(e,b)
                d=len(b["order"])
                s=b["gamma_poles_max"]
                assert d+s==b["finite_weight_max"]<=6
                meta=dict(chart=b["chart"],d=d,s=s,degree_gap=k-6-len(ids))
                if d+s==6:
                    meta.update(classify(ids,b["gauge"],b["method"]=="folded"))
                    classes[meta["rule"],meta.get("conic","-")]+=1
                else:
                    meta.update(rule="already_short")
                cap=min(d+s,5)
                bound[cap]+=1
                report.append(meta)
            counts[k,len(row["branches"][0]["order"])+row["branches"][0]["gamma_poles_max"]]+=1
            rows.append(dict(id=index,k=k,traces=len(L),branches=report))
    assert len(rows)==630 and sum(traces.values())==1128099 and sum(bound.values())==819
    assert sum(classes.values())==535
    out=dict(scope="RR m=1, all integer powers; weight at b^j at most 5+j",
             plan_sha256=digest(plan),raw_sha256=digest(source),groups=len(rows),branches=sum(bound.values()),
             traces=sum(traces.values()),input_b_power=dict(sorted(traces.items())),
             cases=[[t,v,n]for(t,v),n in sorted(classes.items())],
             weight_cap=dict(sorted(bound.items())),input_counts=[[k,h,n]for(k,h),n in sorted(counts.items())],
             rows=rows)
    print({k:v for k,v in out.items()if k!="rows"},flush=True)
    store(target,out)
    return out


if __name__=="__main__":
    install(850)
    certify()
