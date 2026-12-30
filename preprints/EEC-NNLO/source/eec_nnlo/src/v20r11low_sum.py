"""Contraction of checkpointed rational Laurent tensors and energy moments."""
from v20r11low_eik import *
@lru_cache(None)
def alternating(cap):
    from v20kq import periods
    return periods(cap)
def load(f):return json.loads(f.read_text(encoding='utf8'))
def sym(x):
    return s.sympify(x,locals={'S':s.Symbol('S')})
def moments(j,top,cap):
    f=wrk/('periods_%d_%d.json'%(j,top))
    if f.exists() and not os.environ.get('R11_REFRESH'):
        a=load(f)
        if len(a)>cap:return [list(map(sym,w))for w in a]
    assert cap<=6
    E=Energy(j,top)
    from v20hard import _private
    engine=_private('v20rvjet_afinal')
    engine.alternating5=lambda:alternating(cap)
    engine.boundary=lambda j0:(E,E.boundary())
    K=engine.high(j,cap)
    checkpoint(f,[[str(val)for val in row]for row in K])
    E.clear()
    return K
def encode(z):
    return {str(k):str(s.expand(v))for k,v in sorted(z.items())if s.expand(v)}
def dot(rows,K):
    @lru_cache(None)
    def moment(i,g,h):return s.expand(sum(reg(g)[l]*K[h-l][i]for l in range(h+1)))
    out=[]
    for c,N,rows0 in rows:
        a=defaultdict(lambda:s.S.Zero)
        for i,g,k,w in rows0:
            v=s.Rational(w)
            for h in range(1-k):
                a[k+h]+=v*moment(i,tuple(g),h)
        out.append([c,N,encode(a)])
    return out
def pair_sum(j,top,lp):
    t=time.monotonic()
    rows=[]
    for N in chains:
        if 3 not in N:continue
        if (max(N)>7 and top not in N)or(max(N)<8 and top!=11):continue
        for c in colors(N,lp):
            A=load(path(N,j,c,lp))
            rows.append([c,N,A.get(str(top),[])])
    cap=-min(v[2]for c,N,a in rows for v in a)
    K=moments(j,top,cap)
    out=dot(rows,K)
    f=('%s_%d_%d'%('lp'if lp else 'nl',j,top))
    save(f,out)
    print(f,'rows',len(out),'cap',cap,'MiB',memory(),'seconds',round(time.monotonic()-t,1),flush=True)
def colors(N,lp):
    return sorted({c for n,c,r,count in tab('input')['scalar'] if n==name(N) and (not lp or not r)})
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--j',default='012');p.add_argument('--top',type=int,nargs='*',default=(11,15))
    p.add_argument('--lp',action='store_true')
    a=p.parse_args()
    for j in map(int,a.j):
        for top in a.top:pair_sum(j,top,a.lp)
