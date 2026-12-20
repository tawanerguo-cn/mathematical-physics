"""Exact, resumable collection of the nonflavor (15),(15,15) jet groups."""
from v20jfull import *
from v20jetline import at_path
from v20raychoose import firsts
import sys
LABEL=['FFF','FFA','FAA']
outfile=results/'v20jfull_base.json'
def tab():
    return {(c,k):r for c in range(3)for k,r in cases(c).items()if set(k[0])=={15}}
def key0(c,k):return str((c,*k))
def allowed(p,J):
    D=initial((15,),p,J)
    v=tuple([0,1,2,3]+[7+i for i in p])
    return firsts(frozenset(k for k in D if len(k)>1),v)
def run():
    data=tab()
    st=time.time()
    out=json.loads(outfile.read_text(encoding='utf8'))if outfile.exists()else {}
    fail={}
    for (c,k),items in sorted(data.items(),key=lambda a:(len(a[0][1][1]),a[0])):
        I,p,J=k
        if len(p)>2:continue
        tag=key0(c,k)
        if tag in out:continue
        try:
            try:r=evaltree(k,c,False,kind=Star)
            except (NotImplementedError,ValueError):
                a=allowed(p,J)
                if not a:raise NotImplementedError(k)
                r=at_path(k,c,a[0][1]);r['method']='ray'
        except Exception as e:
            fail[tag]=(type(e).__name__,str(e))
            continue
        out[tag]=r
        if len(out)%10==0:print(len(out),len(fail),round(time.time()-st,2),flush=True)
        outfile.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
        gc.collect()
    print('done',len(out),sum(a['count'] for a in out.values()),len(fail),Counter(v[0]for v in fail.values()),flush=True)
    (results/'v20jfull_fallback.json').write_text(json.dumps(fail,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
