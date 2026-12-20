"""Alternate paths on the 11 domain. Minimize non-standard tangent letters."""
from v20rmvglobal_short import *
from v20rmvglobal_fubini import needed
import gc
def source(r,p):
    N,I,R,B=[tuple(r[t])for t in ('N','I','R','B')]
    if p['method']=='full':return physical(N,I,R,B,p['fix'],p['pivot'],p['choice'])['polys']
    if p['method']=='split':return splitcore()
    return chart(B,N,p['fix'],p['style'])

@lru_cache(50000)
def coeff(p):
    return tuple((tuple(map(int,k)),v)for k,v in cache[p].terms())
@lru_cache(150000)
def layer(p,j,rem):
    if cache[p].degrees()[j]!=1:return None
    def mini(h):
        return min(((tuple(k[abs(v)-1]*(1 if v>0 else -1)for v in rem),c)for k,c in coeff(p)if k[j]==h),default=None)
    u=mini(0)
    if not u:return None
    v=mini(1)
    return tuple(x-y for x,y in zip(u[0],v[0])),str(-u[1]/v[1])
def readlayers(W,j,rem):
    groups=defaultdict(set)
    for p in W:
        z=layer(p,j,rem)
        if z:groups[z[0]].add(z[1])
    return list(groups.values())
def scorelayers(Y):
    if any(not L<=roots for L in Y):return (1000,1000,1000)
    return (sum(len(L-{'-1'})>1 for L in Y),sum(len(L-{'-1'})for L in Y if L!={'1'}),sum(len(L-{'-1','1'})for L in Y))
def scoreof(p):
    out=[]
    for r in p['steps']:
        H=defaultdict(set)
        for k,c in r['roots']:H[tuple(k)].add(c)
        out.extend(H.values())
    return scorelayers(out)
def paths(F,dim,cap=56,target=(99,99,99)):
    D,S=fubini(F,cap)
    if not S or D[S]or S.bit_count()!=dim:return
    best0=target;optimum=None
    @lru_cache(None)
    def legal(B):
        A=[]
        for j in range(len(names)):
            q=B^(1<<j)
            if q<B and q in D and any(cache[t].degrees()[j]for t in D[q]):
                H=step(D[q],j,cap)
                if H is not None and set(D[B])<=set(H):
                    A.append((j,q))
        return A
    def rec(B,rev,score):
        nonlocal best0,optimum
        if score>=best0:return
        if not B:
            best0=score;optimum=rev
            return
        choices=[]
        for j,q in legal(B):
            L=readlayers(D[q],j,rev)
            new=tuple(w+z for w,z in zip(score,scorelayers(L)))
            if new<best0:choices.append((new,j,q))
        for new,j,q in sorted(choices):
            if new>=best0:break
            rec(q,(j+1,)+rev,new)
            if q:rec(q,(-j-1,)+rev,new)
    rec(S,(),(0,0,0))
    if optimum is None:return
    path=''.join(names[abs(j)-1]for j in optimum)
    q=S;masks={}
    for s in reversed(optimum):
        j=abs(s)-1
        if q not in masks:masks.update({v:t for v,t in needed(F,D,q).items()if v not in masks})
        if j not in masks[q]:masks[q].append(j)
        q^=1<<j
    assert q==0
    return dict(path=path,signs=[1 if j>0 else -1 for j in optimum],score=list(best0),S=S,masks=masks)

def alternatives(r):
    p=r['plan'];seen=set()
    N,I,R,B=[tuple(r[t])for t in ('N','I','R','B')]
    yield source(r,p),{k:v for k,v in p.items()if k in ('fix','pivot','choice','method','style')}
    if not R and 7 in B and len(I)==4 and I[0]==0 and N[-1]==15:
        for j,s in product((2,0,1),(0,1)):
            yield chart(B,N,j,s),dict(fix=j,style=s,method='fubini')
    for fix,pivot,choice in product((2,0,1),I,(0,*B)):
        yield physical(N,I,R,B,fix,pivot,choice)['polys'],dict(fix=fix,pivot=pivot,choice=choice,method='full')
def run(mode=0):
    guard(860)
    T=read('short')
    target='descent'
    out={}
    if (results/f'v20rmvglobal_{target}.json').exists():out=read(target)
    for i,r in enumerate(T):
        start=time.time()
        if len(r['B'])==3:continue
        p=r['plan'];dim=len(p['path'])
        sc=scoreof(p)
        if sc==(0,0,0)or mode<2 and not sc[0]:continue
        if str(i)in out:sc=tuple(out[str(i)]['score'])
        if sc==(0,0,0)or mode<2 and not sc[0]:continue
        best=sc;seen=set()
        for F,h in alternatives(r):
            if F in seen:continue
            seen.add(F)
            w=paths(F,dim,target=best)
            if w:
                out[str(i)]=dict(**h,**w)
                best=tuple(w['score'])
                if best==(0,0,0)or mode<2 and not best[0]:break
            if mode in (0,3):break
        print(i,sc,'->',best,len(seen),len(cache),round(time.time()-start,3),flush=True)
        save(target,out)
    return out
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 0)
