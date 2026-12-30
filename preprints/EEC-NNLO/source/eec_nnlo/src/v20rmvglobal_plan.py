"""Rational alphabets for the compactified 11 families, independent of their integer degrees."""
from v20rmvglobal import *
from v20rmv_merge import chart
from v20rmv_cgraph import graphsolve,project,complete
from v20rmv_fb import check as fubini
from itertools import product
def pathsets(F,path,method):
    W=F
    if method=='graph':G=complete(F)
    if method=='fubini':
        D,o=fubini(F);q=0
    for x in path:
        j=names.index(x)
        yield W,j
        if method=='graph':
            W,G=project(W,G,j)
        elif method=='fubini':
            q|=1<<j
            F1=step(W,j,56)
            assert F1 is not None and set(D[q])<=set(F1)
            W=D[q]
        else:W=step(W,j,56)
    assert not W

def flags(F,path,method='full'):
    rec=[]
    for h,(W,j)in enumerate(pathsets(F,path,method)):
        rem=tuple(names.index(i)for i in path[h+1:])
        assert all(cache[t].degrees()[j]<=1 for t in W)
        def leading(p):
            return min((tuple(int(m[k])for k in rem),c)for m,c in p.terms())
        roots=[]
        for s in W:
            d,b=parts(s,j)
            if b is None or not d:continue
            (u,c),(v,f)=leading(d),leading(b)
            k=tuple(w-t for w,t in zip(u,v))
            roots.append((k,str(-c/f)))
        neg=[s for s in W if any(c<0 for _,c in cache[s].terms())]
        rec.append(dict(axis=path[h],n=len(W),mixed=neg,roots=sorted(set(roots))))
    return rec

def pick(N,I,R,B):
    assert not set(B)-{5,6,7}
    assert not set(R)-{11,13,14}
    for fix in (2,0,1):
        for pivot in I:
            for choice in (*B,0):
                y=physical(N,I,R,B,fix,pivot,choice)
                F=y['polys']
                p=solve(F)
                if p:return dict(fix=fix,pivot=pivot,choice=choice,method='full',path=p,steps=flags(F,p))
    if N[-1]==15 and 7 in B and len(I)==4 and N[:1]==(0,)and I[0]==0:
        assert not R
        for style in (0,1):
            for fix in (2,0,1):
                F=chart(B,N,fix,style)
                p=solve(F)
                if p:return dict(fix=fix,style=style,method='merge',path=p,steps=flags(F,p))
                p=graphsolve(F,complete(F))
                if p:return dict(fix=fix,style=style,method='graph',path=p,steps=flags(F,p,'graph'))
    return None
def main():
    data=json.loads((results/'v20rmvglobal_rays.json').read_text(encoding='utf8'))
    counts=Counter();alphabet=Counter();signed=Counter()
    for i,row in enumerate(data):
        args=tuple(tuple(row[k])for k in ('N','I','R','B'))
        Y=pick(*args)
        row['plan']=Y
        if not Y:
            counts['missing']+=1
            print('missing',i,*args,flush=True)
            continue
        counts[Y['method']]+=1
        alphabet.update(c for r in Y['steps']for t,c in r['roots'])
        signed[any(r['mixed']for r in Y['steps'])]+=1
        if i%100==0:print(i,counts,alphabet,signed,flush=True)
    print('TOTAL',counts,alphabet,signed,flush=True)
    (results/'v20rmvglobal_plan.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':main()
