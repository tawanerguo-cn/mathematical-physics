"""Sparse logarithmic moment recurrences. Each difference of simultaneous roots is one affine factor."""
from collections import defaultdict
from functools import lru_cache
from v20rpair_euler import *
from v20rvjet_euler import addterm,names,degrees,factor,monadd
from v20rfseven_guard import usage
from v20rvjet_fastpush import FastEuler
@lru_cache(None)
def byte(i):
    # Local indices do not depend on the shared polynomial interning order.
    if i not in slots:
        slots[i]=1<<(8*(1+len(slots)))
    return slots[i]
slots={}
def decode(p):
    out=[]
    rem=p-p%256
    for i,s0 in slots.items():
        n=((rem+128*s0)//s0)%256-128
        rem-=n*s0
        if n:out.append((i,n))
    out=tuple(sorted(out))
    d=p-sum(byte(i)*n for i,n in out)
    assert 0<=d<120,(p,d,out)
    return out,d
def encode(p):
    return sum(byte(i)*n for i,n in p)
def signshift(d):
    c,g=factor(d)
    return c,encode(g)
def uniaxis(e,T,debug=False):
    # t,h have scalar residues. Labels of prior components are spectators.
    M=e.M
    nr=len(M)
    f=[m[0,0]for m in M]
    assert all(v==eye(e.n)*w for v,w in zip(M,f))
    co=[];r=[];positions={}
    for j,p in enumerate(e.poles):
        m=p.derivative(e.name)
        assert m in (1,-1)
        v=Q(1 if m==1 else -1)
        co.append(v);r.append(names.index(e.name))
        r[-1]=__import__('v20rvjet_euler').C.gen(e.var)-p*int(v)
        positions[e.ids[j]]=j
    out={}
    buckets=defaultdict(dict)
    for (powers,k),v in T.items():
        if not v.length():continue
        x=[0]*nr;p=k;par=0
        for i,n in powers:
            if i in positions:
                j=positions[i];x[j]+=n
                if co[j]<0:par+=n
            else:
                assert not degrees[i][e.var]
                p+=byte(i)*n
        buckets[tuple(x)][p]=-v if par%2 else v
    T.clear()
    queue=defaultdict(set)
    def rank(K):
        return (sum(max(n,0)for n in K),sum(max(n,0)for n in K[1:]),int(min(K)>=0),sum(max(-n,0)for n in K))
    for K in buckets:queue[rank(K)].add(K)
    tick=time.time()
    dy=0
    def upd(K,v0,Q0,dx,sg,factor0=None):
        K=tuple(K)
        assert rank(K)<rank(Q0),(K,Q0)
        L=buckets[K]
        queue[rank(K)].add(K)
        if factor0 is None:
            for q,v in v0.items():
                if v.length():addterm(L,q+dx,v if sg==1 else -v)
        else:
            w=factor0 if sg==1 else -factor0
            for q,v in v0.items():
                if v.length():addterm(L,q+dx,v*w)
    def step(K,ops):
        q=list(K)
        for i,h0 in ops:q[i]+=h0
        return tuple(q)
    @lru_cache(None)
    def diff(i,j):return signshift(r[j]-r[i])
    while queue:
        rank0=max(queue)
        if debug:print('rank',rank0,sum(len(z)for z in buckets.values()),len(out),round(time.time()-tick,2),usage(),flush=True)
        for K in queue.pop(rank0):
            E=buckets.pop(K);s0=sum(K)
            if not E:continue
            pos=[j for j,n in enumerate(K)if n>0]
            neg=[j for j,n in enumerate(K)if n<0]
            if pos and (neg or max(pos)>0):
                i=max(pos);j=neg[0]if neg else 0
                sg,dx=diff(i,j)
                upd(step(K,[(i,-1),(j,1)]),E,K,0,1)
                upd(step(K,[(i,-1)]),E,K,dx,sg)
            elif len(neg)>=2:
                i,j=neg[:2]
                sg,dx=diff(i,j)
                upd(step(K,[(i,1)]),E,K,-dx,sg)
                upd(step(K,[(j,1)]),E,K,-dx,-sg)
            elif neg and s0==-1:
                i=neg[0]
                F=e.Y[i]
                rows=[[(j,u)for j,u in enumerate(row)if u]for row in F.tolist()]
                for q,v in E.items():
                    if not v.length():continue
                    k=q%256
                    for j,w in rows[k]:addterm(out,q-k+j,v*w)
            elif neg:
                i=neg[0]
                c=Series([0,1],prec=NQ)/Series([-s0-1,-f[i]],prec=NQ)
                S0=step(K,[(i,1)])
                for j,bj in enumerate(f):
                    if not bj or i==j:continue
                    sg,dx=diff(i,j)
                    upd(step(S0,[(i,1),(j,-1)]),E,K,-dx,sg,c*bj)
                    upd(S0,E,K,-dx,-sg,c*bj)
            else:
                c=Series([0,-1],prec=NQ)/Series([s0+1,sum(f)],prec=NQ)
                for j,bj in enumerate(f):
                    if not bj or not j:continue
                    sg,dx=diff(0,j)
                    upd(step(K,[(j,-1)]),E,K,dx,sg,c*bj)
    return {decode(p):v for p,v in out.items()if v.length()}
if __name__=='__main__':
    import v20rfseven_guard as mem
    mem.install(930)
    from v20rpair_compact import post
    from v20rvjet_euler import compress
    from v20rpair_h import Mixed
    for (c,sev),T in load(2,'schur').items():
        if c not in (6,0):continue
        G,I=matrices(sev)
        Z=inputs(T,3-int(sev))
        for xp in G[:-1]:
            Z=uniaxis(xp,Z,False)
            print('pass',xp.name,shape(Z),usage(),flush=True)
        R0=Mixed(G[-1]).run(compress(Z))
        out=I.contract({k:Series([0]+v.coeffs()[:7],prec=NQ)for k,v in R0.items()})
        val=norm(2,sev,{k-1:v for k,v in out.items()if k>-6})
        ref=json.loads((results/f'v20rpair_2_schur_part{c}_{int(sev)}.json').read_text())
        print('compare',c,sev,[s.expand(q-s.sympify(ref[str(k)]))for k,q in val.items()],flush=True)
