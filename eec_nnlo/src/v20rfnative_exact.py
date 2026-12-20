"""Final b=-epsilon coefficients, keeping all W-bearing parents separate."""
from collections import Counter,defaultdict
from functools import lru_cache
import gzip,json,sys,time
import sympy as sy
from v20input import Q,results,colors,save_lines
from v20rfnative import b,Rat,cap,native,project,degree,pack
from v20rfnative_reduce import reduce_table,read,batches
from v20rfnative_contact import evaluate
from v20rfnative_res import exception,resonances
from v20jetmix_exact import O,decode,transport,periods,N,gamma_ratio,mul

I=(7,13)
assert cap==N+1
def groups(power,tag):
    if tag=='native':
        yield from native(power)
    else:
        from v20rfamix_base import rows
        assert power==1
        for M,J,l,P in rows(tag,False):
            if M!=I:continue
            assert all(degree(M,J,x)==-l for c,j,x,d,n,q in P)
            yield J,P

def divisor(tag):
    if tag=='native':return 1
    from v20rfamix_base import denominator
    return denominator(tag,b)

def read_tag(power,tag,again=False):
    if tag=='native':
        batches(power,again)
        return read(power)
    D=[];rows=[]
    for J,P in groups(power,tag):
        key='_'.join(map(str,J)) or '0'
        f=results/f'v20rfnative_{power}_{tag}_J{key}.jsonl.gz'
        if not f.exists() or again:
            T=project(pack(I,J,P))
            print('descendant',tag,J,len(P),len(T),flush=True)
            raw=reduce_table(T,True)
            rec=dict(N=power,I=I,J=J,count=len(P),colors=Counter(p[0]for p in P),
                     patterns=len(set(tuple(p[3])for p in P)),projected=len(T),reduced=len(raw))
            save_lines(f,[rec,*raw])
        with gzip.open(f,'rt',encoding='utf8')as fp:
            d=json.loads(next(fp));raw=list(map(json.loads,fp))
            assert d['count']==len(P) and len(raw)==d['reduced']
        D.append(d);rows.extend(raw)
    assert D,tag
    return D,rows

def contacts(power,tag):
    bycol=defaultdict(list)
    for J,P in groups(power,tag):
        for c,j,x,d,n,q in P:
            if tag=='S' and exception(x,d):continue
            w=Rat([0]*j+[Q(n,q)],prec=cap)
            bycol[c].append((c,x,d,J,degree(I,J,x),w))
    ans={}
    for c,V in bycol.items():
        ans[c]=evaluate(V)
        print('contact',tag,c,ans[c]['powers'],ans[c]['terms'],flush=True)
    if tag=='S':
        for c,v in resonances().items():
            ans[c]['resonance']=v
    return ans

def angular(raw,W):
    """Reuse the same Fuchsian system; checks both spurious residues for every label."""
    t=time.monotonic()
    G=periods(N)
    total=defaultdict(lambda:[O]*cap)
    poles=defaultdict(lambda:[O]*cap)
    # The S parent has a genuine pole at t=1. Its absolute sign and size
    # are checked by independent Beta integrals below. All midpoint tests stay on.
    regular=[r for r in raw if r[1][0]!='S' or not 160<=r[3]<320]
    for side in (True,False):
        R=transport(side,G,regular)
        print('transport',side,round(time.monotonic()-t,1),flush=True)
        d=len(R[0][0]);assert d==160
        for o,key,c,i,a in raw:
            if o!=side:continue
            H=total[tuple(key),c]
            u,v=divmod(i,d)
            for j,z in enumerate(a):
                y=Q(z)
                if y:
                    for k in range(cap-j):H[j+k]+=R[u][k][v]*y
                    if u==1 and key[0]=='S':
                        for k in range(cap-j-1):poles[c][j+k+1]+=R[3][k][v]*y
    pref=mul(gamma_ratio((2,-2,-1),(1,1)),[4 if k%2==0 else 0 for k in range(cap)])
    T={idx:mul([decode(w)for w in V],pref)for idx,V in total.items()}
    if 'S' in W:
        for c,A in W['S'].items():
            residue=mul([decode(w)for w in poles[c]],pref)
            B=A.get('resonance',{}).get('pole',[0]*cap)
            assert all(not sy.expand(u-v)for u,v in zip(residue,B)),(c,residue,B)
            # The right tangential base uses 2(1-t), so FP[(1-t)^rho]
            # includes exp(-rho log 2) acting on the residue.
            V=T[('S',),c]
            T[('S',),c]=[sy.expand(u-v*sy.log(2))for u,v in zip(V,residue)]
    return T

def final(power,tag,info,T,W):
    end=1 if power==0 else 0
    inv=Rat([1],prec=cap)/divisor(tag)
    def normal(v):
        return {j-5:sy.expand(sum(v[k]*sy.Rational(str(inv[j-k]))for k in range(j+1)))
                for j in range(6+end)}
    cnt=Counter()
    for d in info:cnt.update({int(c):n for c,n in d['colors'].items()})
    assert set(cnt)==set(W)
    ans={}
    for c in sorted(cnt):
        parts=[]
        tot=[sy.S.Zero]*cap
        for d in info:
            J=tuple(d['J'])
            values=T.get(((tag,)+J,c),[sy.S.Zero]*cap)
            if not d['colors'].get(str(c),0):
                assert not any(values)
                continue
            parts.append(dict(J=J,b=normal(values)))
            tot=[x+y for x,y in zip(tot,values)]
        U=normal(tot);V=normal([W[c]['b'][j-5]for j in range(cap)])
        r=W[c].get('resonance',{})
        pole=normal(r.get('pole',[0]*cap));Z=normal(r.get('contact',[0]*cap))
        B={j:sy.expand(U[j]+V[j]+Z[j])for j in U}
        if power:assert not any(v.free_symbols for v in B.values()),B
        ans[c]=dict(color=colors[c],count=cnt[c],b=B,angular=U,contact=V,
                    rho_pole=pole,resonant_contact=Z,resonant_rows=r.get('count',0),
                    contact_orders=W[c]['powers'],contact_terms=W[c]['terms'],angular_by_J=parts)
        print(tag,c,cnt[c],B,flush=True)
    out=dict(N=power,tag=tag,I=I,count=sum(cnt.values()),groups=info,
             scope='K in b=-epsilon, Q^-rho finite part. Includes W contact and divides the parent denominator. Only native belongs to original I=(7,13).',
             values=ans)
    f=results/f'v20rfnative_{power}_{tag}.json'
    f.write_text(json.dumps(out,default=str,indent=1)+'\n',encoding='utf8')
    return out

def run(power,tags,again=False):
    info={};raw=[];W={}
    for tag in tags:
        W[tag]=contacts(power,tag)
        info[tag],V=read_tag(power,tag,again)
        raw.extend((o,[tag,*J],c,i,p)for o,J,c,i,p in V)
    T=angular(raw,W)
    return {tag:final(power,tag,info[tag],T,W[tag])for tag in tags}

if __name__=='__main__':
    args=sys.argv[2:]
    run(int(sys.argv[1]),[t for t in args if t!='--again']or ['native'],'--again'in args)
