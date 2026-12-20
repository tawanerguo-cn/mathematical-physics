"""Independent detector projection for 03 and 013, with both Lambda insertions."""
from v20r11low import *
from v20rvjet_rat import R,b,s,norm,combine,put,reg,Series
from v20rvjet_aan import alpha_rational
from v20rvjet_aweight import cv,ser_r
from v20rvjet_astage import grouped
from v20jreik import loop,mapx,add
from v20r11low_angular import angular
from v20jreik_solve import Energy
from functools import lru_cache
import gc,os
trace=bool(os.environ.get('R11_TRACE'))
def report(*args):
    if trace:print('trace',round(time.monotonic()-mark,2),*args,'MiB',memory(),flush=True)
mark=time.monotonic()
def prepare_pair(N,j,rows0):
    assert 3 in N
    n,H=norm()
    meas=tuple(int(j!=i)for i in (2,1,0))+(0,0,0)
    pre=defaultdict(dict)
    for key,w in rows0.items():
        m,k,W,Z,A,nu,eta=key
        ns=(m[0]-A,*m[1:])
        assert sum(ns)==k-2
        ex=add((*W[::-1],*(-t for t in Z[::-1])),meas)
        if eta:parts=loop(N,A,nu,eta)
        else:
            c,G=alpha_rational(m,W,Z,A,nu,eta,N)
            parts=[(11,G,{((0,)*6,0):c})]
        for top,L,T in parts:
            for (dx,i),v in T.items():
                put(pre[top],(ns,add(ex,dx),i,L),v*w)
    report('pre',sum(map(len,pre.values())))
    if not os.environ.get('R11_DIRECT'):
        from v20r11low_compact import multiply
        out={top:multiply(t,j,top) for top,t in pre.items()}
        report('mul',sum(map(len,out.values())))
        return out
    out=defaultdict(dict)
    for top,t in pre.items():
        d=3 if top==15 else 2
        for (ns,ex,i,L),v in t.items():
            if not v:continue
            t=time.monotonic()
            M,G=angular(j,0,ns)
            if time.monotonic()-t>.1:report('angular',ns,len(M))
            g=combine(H,L,G);u=v*n
            for (dx,k),a in M.items():
                put(out[top],(mapx(add(ex,dx)),k*d+i,g),a*u)
    report('table',sum(map(len,out.values())))
    return {t:{k:v for k,v in p.items()if v}for t,p in out.items()}

def reduce_pair(E,T):
    # Two logarithmic Euler integrals remain. Each pulls out one power b^-1.
    d=max(3,-min(v.val() for v in T.values()))
    assert d<=5,d
    w=b**(d-3)
    row={k:cv(v*w)for k,v in T.items()}
    ser_r.cache_clear()
    report('series',len(row))
    for stage in (1,2):
        row=grouped(stage,E,row,trace)
        report('grouped',stage,len(row))
    a=[]
    for (p,i,g),v in row.items():
        assert not p
        for m,q in enumerate(v.coeffs()):
            if q and m<=d+2:a.append([i,g,m-d-2,str(q)])
    return a

def key0(N,j,c,lp):
    # Windows volumes may compare file names without regard to case.
    token={'FFf':'FF_nf','Fff':'F_nf2'}.get(c,c)
    return ('lp_'if lp else 'nl_')+name(N)+'_'+str(j)+'_'+token

def path(N,j,c,lp):return wrk/(key0(N,j,c,lp)+'.json')
def checkpoint(f,d):
    f.parent.mkdir(parents=True,exist_ok=True)
    partial=f.with_suffix('.partial')
    partial.write_text(json.dumps(d)+'\n',encoding='utf8')
    partial.replace(f)

def run_pair(Ns,js,colors=(),lp=False):
    start=time.monotonic()
    for j in js:
        E={}
        for N in Ns:
            if 3 not in N:continue
            for c,X in projected(N,2-j,lp):
                f=path(N,j,c,lp)
                if (colors and c not in colors) or (f.exists()and not os.environ.get('R11_REFRESH')):continue
                tables=prepare_pair(N,j,X)
                vals={}
                for top,w in tables.items():
                    if not w:continue
                    if top not in E:E[top]=Energy(j,top)
                    vals[top]=reduce_pair(E[top],w)
                    print(f.stem,top,len(X),len(w),len(vals[top]),'cap',-min((u[2]for u in vals[top]),default=0),
                          'MiB',memory(),'s',round(time.monotonic()-start,1),flush=True)
                    if memory() and memory()>380:E[top].clear();gc.collect()
                checkpoint(f,vals)
        for e in E.values():e.clear()
        gc.collect()

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--j',default='012');p.add_argument('--n',nargs='*')
    p.add_argument('--c',nargs='*');p.add_argument('--lp',action='store_true')
    a=p.parse_args()
    run_pair([N for N in chains if not a.n or name(N)in a.n],list(map(int,a.j)),a.c,a.lp)
