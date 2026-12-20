"""Exact first energy primitive and the k connection for W through b^1."""
from v20fourw_expr import *
from v20four_gpl import linear
from v20four_k import unpack,accum,connection,parse
from v20fourw_boundary import boundary
import v20four_words as vw

def read(c):
    return json.loads(gzip.decompress((root/f'results/v20fourw_parts{c}.json.gz').read_bytes()))
def setup():
    functions()
    a={'0':Rat(0),'1':Rat(1)}
    for c in range(6):
        for tags,rows in read(c):
            for p,n,u,d in rows:
                if p is not None:a[p]=parse(p)
            for i,l,d,w in tags:
                for e in list(l)+list(d):
                    for f in ([args[e],(1-args[e]).reduce()]if e in d else [args[e]]):
                        for p in (f.num,f.den):
                            if not p:continue
                            for F,n in linear(p):
                                if degree(F):
                                    s=root_t(F)
                                    a[description(s)]=s
    vw.alphabet=sorted(a)
    vw.letters.clear()
    for i,p in enumerate(vw.alphabet):vw.letters[i]=a[p]
    vw.integral.cache_clear()
    return vw.alphabet
def sign(P):
    return 1 if P(Q(1,3),Q(2,5),Q(1,2),*([0]*8))>0 else -1
def orient(r):
    return r if sign(r.num)==sign(r.den)else -r

@lru_cache(None)
def log(p):
    return vw.logexpr(orient(args[p]))
@lru_cache(None)
def li(p):
    r=args[p]
    if lead(r.num)[1]<lead(r.den)[1] or sign((1-r).num)!=sign((1-r).den):
        h=2 if sign(r.num)==sign(r.den)else -1
        v=log(p)
        z2={((),('1',),()):Q(1)}
        t=1/r
        return vw.add((h,z2),(-1,vw.times(v,v,True)),(-1,regular(t.reduce())))
    return regular(r)
def regular(f):
    p=description(at0(f))
    out={((),(p,),()):Q(1)}if p!='0' else {}
    for j,v in vw.dlog(f).items():
        for (L,D,W),u in vw.logexpr(orient((1-f).reduce())).items():
            vw.inc(out,(L,D,(j,)+W),-u*v)
    return out

@lru_cache(None)
def expand(tags):
    out={}
    for i,l,d,w in json.loads(tags):
        q=Q(w)
        if d:a=li(d[0])
        elif not l:a=vw.const
        elif len(l)==1:a=log(l[0])
        else:a=vw.times(log(l[0]),log(l[1]))
        for label,u in a.items():vw.inc(out,(i,label),q*u)
    return [(i,*label,u)for (i,label),u in out.items()if u]
@lru_cache(None)
def block(tags,p,n):
    out={}
    p=vw.alphabet.index(p)if p is not None else None
    for i,l,d,w,c in expand(tags):
        for W,r in vw.integral(p,n,w).items():
            vw.inc(out,(i,l,d,W),r*c)
    return [(i,(l,d,w),v.reduce())for (i,l,d,w),v in out.items()if v]

def column(c):
    st=time.time()
    out=boundary(c,vw.alphabet)
    count=0
    for tags,rows in read(c):
        tag=json.dumps(tags,separators=(',',':'))
        for p,n,u,d in rows:
            w=unpack(u,d)
            pref=[]
            for i in range(3):
                v0={tuple(j[:3])+(j[3]+i+1,)+tuple(j[4:]):r for j,r in w.num.terms()if j[3]+i<=2}
                pref.append(Rat(ring.from_dict(v0),w.den))
            for i,key,t in block(tag,p,n):
                if pref[i]:accum(out,key,pref[i]*t)
                count+=1
    out={k:r.reduce()for k,r in out.items()if r}
    print('column',c,'before',count,'after',len(out),sum(len(t.num)+len(t.den)for t in out.values()),
        round(time.time()-st,2),flush=True)
    return out

def collect():
    st=time.time()
    alphabet=setup()
    print('alphabet',alphabet,flush=True)
    output=[column(c)for c in range(6)]
    d=connection(output,alphabet)
    d['basis']=basis;d['name']='b^2 W / P(b), through b^3'
    print(d['stats'],d['rational_polys'],d['connection_polys'],round(time.time()-st,2),flush=True)
    with gzip.GzipFile(str(root/'results/v20fourw_k.json.gz'),'wb',mtime=0)as fp:
        fp.write(json.dumps(d,separators=(',',':')).encode())
if __name__=='__main__':collect()
