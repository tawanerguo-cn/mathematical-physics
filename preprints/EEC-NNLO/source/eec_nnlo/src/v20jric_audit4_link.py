"""Link the A3 Mellin candidate rays to the three-particle homogeneous tensor sources."""
from v20jric_audit4 import *
from v20rvjet_raw import valid,cov
from v20input import files,perms,load,colors,save_lines
from flint import fmpq_poly as Poly
from v20rvjet_region import index,R,reorder,bases
from v20rvjet_scalar import rows as reference,lower
import gc
def labels():
    links=defaultdict(set);freq=Counter()
    for i,(e,M,row)in enumerate(routes('RV')):
        V=directions('RV')[i][2]
        for j in candidate('RV',i):
            v=V[j]
            h=2 if v[0]<0 else 3
            assert tuple(v[:2])==((-1,1)if h==2 else (2,2))
            u=v[-len(M):]
            I=tuple(t for t,k in enumerate(u)if k==min(u))
            assert I in list(valid(M,h))
            expected=[int((m>>h)&1)*(2 if h==3 else 1)-(2 if h==3 else 0)for m in sorted(set(e))]
            assert v[2:len(v)-len(M)]==expected
            for c in {t[-1]for t in row if t[-1]<3}:freq[colors[c],h]+=1
            for source,n,p,rev,col in row:
                if col>=3:continue
                loc=perms[p].index(h);det=tuple(sorted((perms[p].index(0),perms[p].index(1))))
                g=tuple(len(M)-1-l for l in I[::-1])if rev else I
                assert det not in links[source,n,loc,g]
                links[source,n,loc,g].add(det)
    return links,freq
def run():
    links,freq=labels();bad=Counter();keyed=Counter()
    Q0=defaultdict(lambda:R.constant(0));all_=Counter()
    for src in files:
        data=load(files[src]);scale=Q(*data.get('multiplier',[1,1]))
        for num,(c,e,M,T) in enumerate(data['rows']):
            if c not in colors[:3]or M[-1].bit_count()<2:continue
            P=R.from_dict({tuple(map(int,t[3]if len(t)==4 else t[3:]))+(int(t[2]),):Q(t[0],t[1]) for t in T})
            for h in range(4):
                for I in valid(M,h):
                    back=int(cov(M[I[0]],h))
                    N,E,p=index(tuple(e),tuple(M),h,back)
                    pp=tuple(p.index(i)for i in range(4))
                    U=P.compose(*reorder(T,pp))
                    if back:U=U.compose(*bases(N))
                    goal=sum(x>>3&1 for x in E)+len(M)-len(I)+1
                    d={a:z for a,z in U.terms()if sum(int(a[j])for j in (2,4,5,10))==goal}
                    if not d:continue
                    keys=links.get((src,num,h,I),())
                    all_[c]+=1
                    keyed[c,len(keys)]+=1
                    if len(keys)!=3:bad[c,E,N]+=1
                    for det in keys:
                        j=tuple(sorted((pp[det[0]],pp[det[1]])))
                        Q0[c,E,N,j]+=scale*R.from_dict(d)
        del data
        gc.collect()
    good=Counter();diff=Counter();scal=Counter()
    residual=defaultdict(Poly)
    ref={(c,E,N):raw for c,E,N,raw in reference()if c in colors[:3]}
    for c,E,N,p in Q0:
        if Q0[c,E,N,p]:ref.setdefault((c,E,N),[])
    for (c,E,N),raw in ref.items():
        if c not in colors[:3]:continue
        T=R.from_dict({tuple(m):Q(v)for m,v in raw})
        for det in combinations(range(3),2):
            val=Q0[c,E,N,det]
            if T==val:good[c]+=1
            else:
                diff[c,N]+=1
                extra=lower(E,N,[[a,str(z)]for a,z in (T-val).terms()])
                for key,d0,x in extra:
                    scal[c,N]+=1
                    residual[c,N,det,key]+=Poly([0]*d0+[x])
    def save():
        for (c,N,det,key),p in residual.items():
            if p:yield c,N,det,key,list(map(str,p.coeffs()))
    save_lines(results/'v20jric_audit4_linkdiff.jsonl.gz',save())
    print('rays',freq,'nonzero',all_,'links',keyed,flush=True)
    print('exact',good,'diff',diff,'scalar differences',scal,flush=True)
    def fmt(d):return {str(k):v for k,v in d.items()}
    out={k:fmt(v)for k,v in dict(mellin_rays_by_color_and_hard=freq,nonzero_source=all_,links=keyed,exact=good,differences=diff,scalar_differences=scal).items()}
    (results/'v20jric_audit4_link.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
