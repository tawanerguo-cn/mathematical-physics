"""Rescale masses by spectator energy sums, moving the angular dependence to D."""
from math import prod
import v20rthree_zero as Z
from v20rthree_adj import planned

E=Z.E


def chart(obj,knot,unit=True,joint="plain"):
    g=E.ring().gens()
    x,y=g[:2]
    one=E.ring().constant(1)
    X,Y,Z0=(one,y,x) if unit else (x,y,one)
    r={2:X,3:Y,4:Z0}
    R=X+Y+Z0
    N=list(g)
    Q=[one]*len(g)
    J=[]
    if unit:
        N[0],N[1]=one,y
        Q[0]=Q[1]=x
        J=[(x,-3)]
    ids=(obj.F if knot else obj.C)["keys"]
    if getattr(obj,"shifted",False):
        H=obj.F["factors"][4]
        last=2+len(ids)
        N[last]*=H
        J.append((H,1))
        ids=tuple(ids)+(0,)
    for j,m in enumerate(ids,2):
        if m>=28:
            continue
        if m:
            W=sum(r[t] for t in E.vset(m))
            Q[j]=W
            J.append((W,-1))
        elif unit:
            Q[j]=x
            J.append((x,-1))
        N[j]*=R
        J.append((R,1))
    if joint!="plain":
        j=2+ids.index(0)
        i=2+ids.index(23)
        if joint=="ratio":
            N[j]*=g[i]
            J.append((g[i],1))
        elif joint=="sum":
            N[j]*=g[i]
            Q[j]*=1+g[j]
            Q[i]*=1+g[j]
            J.extend([(g[i],1),(1+g[j],-2)])
        else:
            raise ValueError(joint)
    U={};maps=[]
    def register(t,s):
        for f,n in t:
            E.expand(U,f,E.identity(1),n*s)
    for key in E.Set(obj.D).keys:
        P=E.pp(key)
        d=tuple(map(int,P.degrees()))
        A=sum((c*prod((a**int(h)*b**(k-int(h)) for a,b,h,k in zip(N,Q,v,d)if k),start=one)
               for v,c in key),E.ring().constant(0))
        B=prod((b**k for b,k in zip(Q,d) if k),start=one)
        forms=[(A,1),(B,-1)]
        maps.append(forms)
        register(forms,int(obj.D[key][0,0]))
    register(J,0)
    D={k:E.exact(v)for k,v in U.items()}
    K=E.Set(D)
    return D,K.product(J),[K.product(t)for t in maps]


def convert(S,J,M):
    out={}
    for c,B in S.items():
        V={}
        for v,p in B.items():
            val=J
            for q,t in zip(v,M,strict=True):
                if q:
                    val=E.mul(val,E.power(t,q))
            f,k=val
            V[k]=V.get(k,0)+p*f
        out[c]={k:p for k,p in V.items()if p}
    return out


def joint_mode(key,branch):
    if key==55:
        return "sum"
    if key==58 or (key==131 and branch.get("endpoint")!=12) or branch.get("shifted"):
        return "ratio"
    return "plain"


def normalize(key,branch,e,S):
    obj=planned(e,branch)
    mode=joint_mode(key,branch)
    D,J,M=chart(obj,tuple(branch.get("knots",())),joint=mode)
    trail={
        11:(2,5,3,4,0,1),
        55:(4,3,2,0,1),
        58:(4,2,5,3,0,1),
        106:(2,5,3,4,0,1),
        131:(2,5,3,6,4,0,1),
        159:(4,5,2,3,0,1),
    }
    order=trail.get(key)
    if branch.get("shifted"):
        order=(4,2,5,3,0,1)
    if key==131 and "pair" in branch:
        order=(2,4,5,3,0,1) if branch["endpoint"]==12 else (4,2,5,3,0,1)
    if key in (105,155):
        order=Z.choose_order(key,branch)[:-2]+(0,1)
    F=frozenset(k for k in D if len(k)>1)
    if order is None:
        v,_=E.fullorder(F,obj.active,True,22,8)
        assert v and v[0]==0
        order=v[3]
    assert sorted(order)==list(obj.active)
    roots=[]
    for i,j in enumerate(order):
        assert E.legal(F,j)
        p=tuple(E.split(k,j)for k in F if E.deg(k)[j])
        assert p and all(t==1 for g in E.flags(p,order[i+1:]) for a,t in g),(key,order,j)
        roots.append(len(p))
        F=E.reduce1(F,j)
    return D,convert(S,J,M),order,dict(chart=mode,roots=roots)


def compare(key,idx):
    from v20rthree_push import cached_branch,fast_step
    from v20rthree_adj import adjacent_paths,audit
    Z.R.ctx.cap=18
    raw,_=Z.prepare([key])
    ext=next(iter(raw[key]))
    t=next(t for t in raw[key][ext]if t[2][0]==ext.count(3))
    polys=Z.create_polys({ext:[t]})
    plans=adjacent_paths(key) if key in (55,131) else Z.orbits()[key]["paths"]
    branch=plans[idx]
    D,S,s,order,fused,stats=cached_branch(polys,branch)
    D1,S1,order1,meta=normalize(key,branch,next(iter(polys)),S)
    rays=audit(D1,S1,order1)
    a,_=Z.F.runbranch(D,S,s,order,fused,False,fast_step)
    b,_=Z.F.runbranch(D1,S1,s,order1,fused,False,fast_step)
    assert a==b,(key,a,b)
    print("chart",key,order1,meta,rays,"terms",sum(map(len,S.values())),"matched",flush=True)
    return dict(key=key,branch=idx,term=t,order=order1,**meta,audit=rays,
                b={c:{j:str(v)for j,v in row.items()}for c,row in b.items()})


def test(keys):
    for key in keys:
        info=Z.orbits()[key]
        branch=max(info["paths"],key=lambda x:x["cost"])
        e=tuple(t for t in next(iter(info["members"].values()))[0] if t!=3)
        knot=tuple(branch.get("knots",()))
        obj=planned(e,branch)
        for mode in ["plain"]+(["ratio","sum"]if key in (58,131)else []):
            D,J,M=chart(obj,knot,joint=mode)
            F=frozenset(k for k in D if len(k)>1)
            v,_=E.fullorder(F,obj.active,True,22,8)
            print(key,mode,v,flush=True)


if __name__=="__main__":
    import sys
    test(list(map(int,sys.argv[1:])))
