"""Early rapidity integration on the exceptional central charts."""
from v20rfseven_guard import install
if __name__=='__main__':install(852)
from v20backrrone_smart import *
from v20backrrone_half import Half

@lru_cache(8192)
def flexpaths(S,idx):
    if not idx:return ((0,(),()),)
    if any(c<=0 for f in S for m,c in f):return ()
    out=[]
    for j in idx:
        T=reduce1(S,j)
        if T is None or len(T)>10:continue
        A=[split(k,j)for k in S if deg(k)[j]]
        rem=tuple(i for i in idx if i!=j)
        for score,path,haz in flexpaths(T,rem):
            bad=[]
            for block in flags(A,path):
                fails={t for _,t in block if t!=1}
                if len(fails)>1 or not fails<={Q(2),Q(1,2)}:break
                if fails:bad.append((j,str(next(iter(fails)))))
            else:
                out.append((score+len(A)**2+int(j<2)*(2**len(idx)),(j,*path),tuple(bad)+haz))
    return tuple(out)

def plans_for(h,ids,plans=baseplans):
    y=ring().gens()[1]
    out=[]
    for plan in plans():
        M=tangent(plan)
        W=combinationsS(h,M)
        S=getset([W[j][0]for j in (0,1,*(k+2 for k in ids))]+([1+y]if plan[0][0]else []))
        for score,order,haz in flexpaths(S,(0,1,2,3)):
            keep=4-min(order.index(0),order.index(1))
            if haz and any(order.index(j)<4-keep for j,t in haz):continue
            out.append((len(haz),score,keep,plan,order,haz))
    return sorted(out)

def flexsolve(k,name,fs,rows,trial=False):
    path=results/f'v20backrrone_d4_{k}_{name}.json'
    if path.exists():return
    h,f,A,g=shape(fs,rows)
    ids=tuple(j for j in (2,4,5,6)if any(w[j]for c,u,v,w in A))
    candidates=plans_for(h,ids);print(k,name,len(A),ids,candidates[:2],flush=True)
    if not candidates:
        bins=defaultdict(dict)
        for key,q in A.items():bins[tuple(i for i in ids if key[-1][i])][key]=q
        if len(bins)<2:return
        vals=[]
        for mask,groups0 in bins.items():
            o=plans_for(h,mask)
            print('subplan',mask,len(groups0),o[:2],flush=True)
            if not o:return
            if trial:continue
            _,score,keep,plan,order,haz=o[0]
            M=tangent(plan)
            def go(h,A,ids):return changed(h,A,ids,M,order)
            vals.append(stage_eval(h,f,groups0,g,True,chart=go,backend=Half()if haz else None,keep=keep))
        if not trial:
            out={c:{str(j):str(sy.expand(sum(sy.sympify(t[c][str(j)])for t in vals)))for j in range(-4,1)}for c in colors}
            path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
        return
    if trial:return
    _,score,keep,plan,order,haz=candidates[0]
    M=tangent(plan)
    def go(h,A,ids):return changed(h,A,ids,M,order)
    out=stage_eval(h,f,A,g,True,chart=go,backend=Half()if haz else None,keep=keep)
    print('ready',k,name,[t['-4']for t in out.values()],flush=True)
    path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    k=int(sys.argv[1])
    for name,fs,rows in inputs(k):
        if name in sys.argv[2:]:flexsolve(k,name,fs,rows,'--trial'in sys.argv)
