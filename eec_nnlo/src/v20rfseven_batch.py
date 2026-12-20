"""Checkpoint dispatcher, native and mixed 7/15 forests. No RG input."""
from v20rfseven_mix import *
from v20rfseven_fast import activate
from v20rfsplit import strong
from v20rfseven_fast import fast as packed
from v20rfpush import run as contracted
from v20rfseven_run import stored
from v20rfseven_rows import cycle
import v20jseven_forward
import ctypes
ctx.cap=14
ctx.threads=1

def available():
    block=(ctypes.c_ulonglong*8)()
    block[0]=64
    assert ctypes.windll.kernel32.GlobalMemoryStatusEx(block)
    return block[2]/2**30

def adaptive(A,L,report=False,combine=True):
    if len(L.order)<=4 and len(A)>90:
        return strong(A,L,next(iter(A.values())).nrows(),1,report)
    return packed(A,L,report,combine)

def source(name,branch):
    if branch=='native':return data(name,1,False)
    return data(name,'mix'+branch)
def external(branch,p,K):
    if cycle(p):return True
    if branch=='native':return p in ((0,1),(0,3),(1,2),(2,3))
    return False

def shuffled(U):
    # Split repeated nested recoil denominators without changing degree.
    groups=defaultdict(lambda:defaultdict(Rat))
    def put(I,J,X,D,w):
        if not w:return
        K=tuple(sorted(set(J)))
        if len(K)<2:groups[K][I,J,X,D,0]+=w;return
        a,d=K
        assert a&d==a and (a^d).bit_count()==1
        y=list(X);y[(a^d).bit_length()-1]-=1
        for m,t in ((d,1),(a,-1)):
            L=list(J);L.remove(m)
            put(I,tuple(L),tuple(y),D,w*t)
    for (I,J,X,D,r),w in U.items():
        if not r:put(I,J,X,D,w)
    return groups

def trim(W):
    return {k:v for k,v in W.items()if not k[-1]and v}
def regular(engines,p,K,X,show=False):
    details=[];value=defaultdict(int)
    for L,Y in shuffled(X).items():
        Y=trim(Y)
        if not Y:continue
        key=p,L
        kind='star'
        if key not in engines:engines[key]=Chart(p,L,kind)
        R=engines[key]
        A=R.expression(Y)
        if not A:continue
        D,E,var=R.lean(A)
        B=paths(D,var)
        if not B:
            D,E=shifted(R.R,D,E);kind='shift';B=paths(D,var)
        assert B,(p,L,'no path')
        order=B[0][1]
        audit=check(D,E,order)
        assert not audit['bad'],(p,L,order,audit)
        if show:print('regular',p,L,order,len(E),audit,flush=True)
        v=contracted(D,E,order,show)
        for j,h in v.items():value[int(j)]+=sy.sympify(h)
        details.append(dict(K=L,method=kind,order=order,**audit))
    return dict(value),details
def close4(branch,name,R,c,U,nums,show=False):
    W,P,cert=solve4(R,U,show)
    B,res=scale_values(branch,W,P)
    return dict(name=name,c=c,b=B,rho_minus1=res,audit=cert,counts=dict(nums))

def unit(branch,name,chosen=None,show=False,limit=False):
    if limit:
        while available()<=6:
            time.sleep(12)
    G=info(branch)['groups'][name]
    p,K=tuple(G['p']),tuple(G['K'])
    if external(branch,p,K):return
    out=archive(branch)
    old=stored(1)if branch=='native'else {}
    ids=[int(c)for c in G['by_color'] if name+'.'+str(c)not in out and name+'.'+str(c)not in old and (chosen is None or int(c)in chosen)]
    if not ids:return
    t0=time.monotonic()
    if 4 in p:
        nums,W=get(branch,name);R=Raw(p,K)
    else:
        nums,W=source(name,branch);R={}
    for c in sorted(ids,key=lambda i:len(W[i])):
        if limit:
            while available()<=6:time.sleep(12)
        print('begin',branch,name,c,len(W[c]),round(available(),1),flush=True)
        try:
            if 4 in p:
                obj=close4(branch,name,R,c,W[c],nums[c],show)
            else:
                val,cert=regular(R,p,K,W[c],show)
                vals,res=scale_values(branch,val,{})
                obj=dict(name=name,c=c,b=vals,rho_minus1=res,audit=cert,counts=dict(nums[c]))
        except Exception as e:
            import traceback
            print('ERROR',branch,name,c,repr(e)[:180],flush=True)
            traceback.print_exc(limit=4)
            continue
        out[name+'.'+str(c)]=obj
        save(branch,out)
        print('done',branch,name,c,min(obj['b'],default=1),obj['rho_minus1'],round(time.monotonic()-t0,1),flush=True)

def main(branches,selection=None,chosen=None,show=False,limit=False):
    v20jseven_forward.fast=adaptive
    for branch in branches:
        G=info(branch)['groups']
        names=selection or sorted(G,key=lambda k:(len(G[k]['p']),G[k]['count']))
        for name in names:
            unit(branch,name,chosen,show,limit)
            gc.collect()
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('branches',nargs='+')
    p.add_argument('--only',nargs='+')
    p.add_argument('--cols',nargs='+',type=int)
    p.add_argument('--show',action='store_true')
    p.add_argument('--limit',action='store_true')
    args=p.parse_args()
    main(args.branches,args.only,args.cols,args.show,args.limit)

