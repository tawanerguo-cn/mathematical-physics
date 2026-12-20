"""Assemble exact jet records with crossed Schwinger or mixed coordinates."""
from v20jfull_hybrid import *
from v20jfull_solve import tab,key0,LABEL
import ast
base=results/'v20jfull_base.json'
signed=results/'v20jfull_signed.json'
def signature(k,data):
    I,p,J=k
    norm=[]
    for l,r in product((0,1),repeat=2):
        perm=[l,1-l,r+2,3-r]
        mv=[ang.index(tuple(sorted((perm[i],perm[j])))) for i,j in ang]
        j0=tuple(sorted(sum(1<<perm[i]for i in range(4)if m>>i&1)for m in J))
        tab={}
        for j,x,d,z,idx in data:
            a=(j,tuple(x[i]for i in perm),tuple(d[i]for i in mv))
            tab[a]=tab.get(a,0)+z
        vals=sorted((a,q)for a,q in tab.items()if q)
        q=vals[0][1]
        norm.append(((I,j0,tuple((a,str(t/q))for a,t in vals)),q,perm))
    return min(norm,key=lambda q:q[0])
def plan(key,col,show=False):
    I,p,J=key
    U=cases(col)[key]
    if len(p)==2:
        if p in ((0,2),(1,3)):
            D,E=angular(I,p,J,U)
            mode='unscaled'
        else:
            cls=FractionChart if 4 in p else Star
            R=cls(*key);D,E=R.lean(R.expression(col,U))
            mode=cls.__name__
    elif len(p)==3 and 4 not in p:
        j,=set(range(4))-set(p)
        s=3 if j in (1,3)else 2
        leaf=next(i for i in p if ang[i][1]==s)
        ch=((s,(7+leaf,)),)
        D,E=hybrid(key,U,ch)
        mode='mix'+str(s)
    else:raise NotImplementedError(key)
    V=search0(D,choosevars(p))
    V=[v for v in V if not v[0]]
    if not V:raise NotImplementedError(('no order',key,len(E),[str(pp(k))for k in D]))
    if show:print('choose',key,mode,len(E),V[0],flush=True)
    return D,E,mode,V[0][-2]
def assemble(show=False,ps=(2,),path=signed):
    ctx.cap=15
    st=time.time()
    db=tab();out=json.loads(base.read_text())
    saved=json.loads(path.read_text())if path.exists()else {}
    out.update(saved)
    failures=[]
    seen={}
    for key,item in out.items():
        c,I,p,J=ast.literal_eval(key)
        a,v,f=signature((I,p,J),db[c,(I,p,J)])
        seen[a]=(key,v,f)
    for (c,k),items in sorted(db.items(),key=lambda u:(len(u[0][1][1]),u[0])):
        I,p,J=k
        key=key0(c,k)
        if key in out or len(p)not in ps or len(p)>=3 and 4 in p:continue
        a,v,f=signature(k,items)
        if a in seen:
            name,s,perm=seen[a]
            method='orbit';order=None
            w=sy.Rational(str(v/s))
            result={h:str(sy.expand(sy.sympify(x)*w))for h,x in out[name]['b'].items()}
            meta=dict(orbit=name,ratio=str(v/s),permutation=[perm[f[i]]for i in range(4)])
        else:
            try:
                D,E,method,order=plan(k,c,show)
                result=push(D,E,order,show,compact=len(p)>2)
                meta={}
            except Exception as e:
                print('failed',key,type(e).__name__,str(e)[:180],flush=True)
                failures.append([key,type(e).__name__,str(e)[:1000]])
                continue
        row=dict(I=I,edges=p,J=J,count=len(items),id=items[0][-1],method=method,
                 order=order,b=result,**meta)
        saved[key]=out[key]=row
        seen[a]=(key,v,f)
        print('done',key,method,len(out),sum(t['count']for t in out.values()),round(time.time()-st,1),flush=True)
        path.write_text(json.dumps(saved,indent=1)+'\n',encoding='utf8')
        gc.collect()
    (results/('v20jfull_unfinished'+str(ps[0])+'.json')).write_text(json.dumps(failures,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':assemble()
