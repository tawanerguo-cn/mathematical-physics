"""Handle the analytic regulator of the four-cycle after integration by parts."""
from v20jfull_cycle import *
from v20jfull_compact import compact
def residue(S,D,E,shift='y'):
    g=ring().gens();s=g[3]
    P=Set(D)
    q=P.lookup[fkey(s)]
    H={};diag=eye(2);log=Mat([[0,0],[1,0]])
    M={};R={}
    for j,k in enumerate(P.keys):
        if j==q:continue
        f=pp(k);h=f.subs({3:0});assert h
        add(H,h,diag*int(D[k][0,0]));M[j]=h
        a=f.derivative(3).subs({3:0})
        if not a:continue
        for t,n in a.terms():
            for i,z in enumerate(t):
                if z:add(H,g[i],zero(2))
        R[j]=a
    (h,t),=S.beta.D.items()
    for k,z in zip(S.K.keys,h):
        if z:add(H,pp(k),log,z)
    if shift=='x':
        (h,t),=(S.x/S.y).D.items()
        for k,z in zip(S.K.keys,h):
            if z:add(H,pp(k),log,z)
    K=Set(H)
    maps={j:K.product([(f,1)])for j,f in M.items()}
    diffs={}
    for j,a in R.items():
        diffs[j]=[K.product([(ring().from_dict({e:c}),1),(M[j],-1)])for e,c in a.terms()]
    A=defaultdict(Poly)
    for k,v in E.items():
        if k[q]>=0:continue
        assert k[q]in (-1,-2),k[q]
        r=K.one
        for j,x in maps.items():
            if k[j]:r=mul(r,power(x,k[j]))
        if k[q]==-1:A[r[1]]+=v*r[0]
        else:
            for j,terms in diffs.items():
                z=Poly([k[j],D[P.keys[j]][0,0]])*v
                if not z:continue
                for p in terms:
                    c,h=mul(r,p);A[h]+=z*c
    return H,{k:v for k,v in A.items()if v}
def order0(D,active):
    L=paths0([pp(k)for k in D],m=active)
    V=[z for z in L if not z[0]and (not z[1]or z[3][-1]==2)]
    if not V:raise NotImplementedError(('order',L[:1]))
    return V[0][-2]
def subtables(k,data):
    I,J,U=turn(k,data)
    if J==(12,13):
        # 1/[(r+s)(x+r+s)] = (1/(r+s)-1/(x+r+s))/x.
        return [(I,(g,),[(n,(x-1,y,r,s),d,q*sgn,i)for n,(x,y,r,s),d,q,i in U])
                for g,sgn in ((12,1),(13,-1))]
    return [(I,J,U)]
def plans(k,data,negative=False,extra=0):
    for I,J,U in subtables(k,data):
        for sec in ((0,1)if J in ((3,),(12,),(5,)) else (None,)):
            S=Square(I,J,sec,negative,extra);D,E=S.get(U)
            yield (J,sec),S,D,E
def compute(k,c,show=False,extra=None,shift='y',verify=True,extra_S=0):
    if extra is None:U=cases(c)[k]
    else:U=extra
    st=time.monotonic();ctx.cap=15
    work={}
    for (J,sec),S,D,E in plans(k,U,extra is not None and not extra_S,extra_S):
        suffix='_'.join(map(str,[c,U[0][-1],*J,sec]))
        path=results/('v20jfull_part_'+suffix+'.json') if extra is None and shift=='y'and verify else None
        if path is not None and path.exists():
            work[str((J,sec))]=json.loads(path.read_text(encoding='utf8'))
            continue
        if show:print('part',J,sec,len(E),round(time.monotonic()-st,1),flush=True)
        A=audit(D,E,list(S.active),show)
        bad=[v for v,n,j in A if not n and j<=0]
        assert all(v==[0,0,1,0,0,0]for v in bad),bad
        p=order0(D,S.active)
        raw=push(D,E,p,show,compact=True)
        if show:print('raw',raw,round(time.monotonic()-st,1),flush=True)
        unit=dict(raw=raw,order=p)
        if bad:
            H,F=residue(S,D,E,shift)
            pp0=order0(H,tuple(i for i in S.active if i!=3))
            if show:print('residue',len(F),pp0,round(time.monotonic()-st,1),flush=True)
            if verify:
                v=push(H,F,pp0,show,compact=True,face=0)
                if show:print('div',v,flush=True)
                unit['div']=v
            f=push(H,F,pp0,show,compact=True,face=1)
            if show:print('corr',f,round(time.monotonic()-st,1),flush=True)
            unit.update(correction=f,face=pp0)
        work[str((J,sec))]=unit
        if path is not None:path.write_text(json.dumps(unit,indent=1)+'\n',encoding='utf8')
    if verify:assert not total(v.get('div',{})for v in work.values()),work
    t=total(p for v in work.values()for p in (v['raw'],v.get('correction',{})))
    return dict(method='square',parts=work,b=t)
def runner(show=False):
    ctx.cap=15
    path=results/'v20jfull_cycle.json'
    db=tab();out=json.loads(path.read_text())if path.exists()else {}
    order=[(13,),(),(3,),(12,13),(12,),(5,)]
    for (c,k),u in sorted(db.items(),key=lambda a:(order.index(a[0][1][2])if a[0][1][2]in order else 9,a[0])):
        I,p,J=k
        if len(p)!=3 or 4 not in p:continue
        if J in ((5,),(12,),(12,13)):continue
        tag=key0(c,k)
        if tag in out:continue
        print('square',tag,len(u),flush=True)
        m=linear(out,c,k,db)if c else None
        if m is None:m=compute(k,c,show)
        row=dict(I=I,edges=p,J=J,count=len(u),id=u[0][-1],**m)
        out[tag]=row
        path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
        gc.collect()
if __name__=='__main__':runner(True)
