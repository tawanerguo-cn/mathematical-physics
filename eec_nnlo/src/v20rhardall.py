"""Proof data for arbitrary integer powers in the RR m=1 Mellin family."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import gc,json,time
import v20a3 as fan
import v20rhard_eval as E
import v20rhard_scan as scan
import v20rhard_knot as K
from v20rhard_adjacent import Adjacent,options
from v20input import results,getlines,colors
from v20rayform import Set
from v20rayaudit import audit
from v20jetr import factors_key
import v20rthree as R3
certificate=results/'v20rhardall.json'
def digest(p):return sha256(p.read_bytes()).hexdigest()
def write(path,value):
    tmp=path.with_suffix('.part')
    tmp.write_text(json.dumps(value,ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf8')
    tmp.replace(path)
def clear():
    scan.cacheclear()
    gc.collect()
def ordinary(e,g):
    F=E.chart(e,g)
    path,_=E.fullorder(F['polys'],F['active'],True,16,6)
    if path and path[0]==0:return dict(method='ordinary',gauge=g,order=path[3])
def directed(e):
    for g in (4,3,2):
        out=ordinary(e,g)
        if out:return [out]
    blocks=K.blocks(e)
    if len(blocks)==2 and all(len(t)>=2 for t in blocks):
        out=[]
        for knot in K.knots(e):
            for g in (4,3,2):
                obj=K.Folded(e,knot,g)
                path,_=E.fullorder(obj.F['polys'],obj.active,True,18,8)
                if path and not path[0]:
                    out.append(dict(method='folded',gauge=g,order=path[3],knots=knot,fused=obj.fused))
                    break
            else:break
        if len(out)==len(blocks[0])*len(blocks[1]):return out
    choices=[]
    for g in (4,3,2):
        for cost,paths in options(e,g):
            choices.append((cost,g,paths))
    if not choices:raise ValueError(('no positive unit order',e))
    cost,g,paths=min(choices,key=lambda x:x[:2])
    return [dict(method='adjacent',gauge=g,order=u['order'],pair=u['pair'],endpoint=u['endpoint'])for u in paths]
def object_for(e,br):
    method,g=br['method'],br['gauge']
    if method=='paired':
        from v20rhardall_bound import Paired
        return Paired(e,tuple(tuple(t) for t in br['pairs']),tuple(br['chosen']),g)
    if method=='ordinary':return E.Ordinary(e,g)
    if method=='folded':return K.Folded(e,tuple(br['knots']),g)
    assert method=='adjacent'
    return Adjacent(e,tuple(br['pair']),br['endpoint'],g)
def layers(D,order):
    # Each entry retains the factors at this stage and the lexicographic
    # exponents of every nonzero root in the integration order.
    F=frozenset(k for k in D if len(k)>1)
    out=[]
    for t,j in enumerate(order):
        assert F and all(E.deg(k)[j]<=1 for k in F)
        Q=sorted(k for k in F if E.deg(k)[j])
        assert Q and all(c>0 for k in F for u,c in k)
        root=[E.split(k,j)for k in Q];axes=order[t+1:]
        def lead(p):
            return min((tuple(int(e[l])for l in axes),int(q))for e,q in p.terms())
        flag=[]
        for a,b in root:
            m,r=lead(a);n,s=lead(b)
            assert r==s and r!=0,(order,j,a,b,r,s)
            flag.append([list(v-u for u,v in zip(m,n)),r,s])
        assert all(c==1 for f in E.flags(root,axes)for h,c in f)
        # All nonzero root differences have fixed sign in the integration interior.
        signs=[]
        for (a,b),(c,d) in combinations(root,2):
            delta=a*d-b*c
            assert delta
            signs.append(int(delta.leading_coefficient()>0)*2-1)
        out.append(dict(axis=j,active=[str(E.pp(k))for k in Q],flags=flag,resultant_signs=signs))
        F=E.reduce1(F,j)
    assert not F
    return out
def geometry(e,br):
    obj=object_for(e,br);D=obj.D
    order=tuple(br['order']);assert sorted(order)==list(obj.active)
    roots=layers(D,order)
    rays=audit(D,[(0,)*len(D)],obj.active,False)
    zeros=[];support=[]
    for v,n,m in sorted(rays):
        assert n>=0
        if not n:
            assert min(v)>=0 and sum(v)==1 and v[0]==v[1]==0
            assert not br.get('fused')or v[-1]==0
            zeros.append(v.index(1))
        support.append([v,n])
    assert sorted(zeros)==list(range(2,len(order)-int(br.get('fused',False))))
    return dict(layers=roots,twists=[[str(E.pp(k)),int(D[k][0,0])]for k in sorted(D)],
                ray_slopes=support,zero_mass_axes=sorted(zeros))
def pole_bound(ext,br):
    single,p,h=E.group(ext)
    if br['method']=='folded':
        if br['fused']:return 1
        return 2
    bits=[j for j in (1,2)if any(i&3==j for i in single)]
    if br['method']=='adjacent':
        bits+=[br['pair'][0]^br['pair'][1]]
    return len(set(bits))
def collect():
    start=time.monotonic()
    plans={};charts=[];known={};output=[]
    A=fan.directions('RR');B=fan.degrees('RR')
    for i,((e,M,V),(L,S),(ext,rows)) in enumerate(zip(A,B,getlines('RR'),strict=True)):
        assert not M and ext==e and sorted(e)==e
        assert len(V)==len(L)==len(S)
        k=ext.count(3)
        reduced=tuple(t for t in ext if t!=3)
        source=Counter()
        for c,j,m,p,q in rows:
            assert len(m)==10 and sum(map(int,m))==len(e)-2 and q and j>=0
            source[c,int(m[0])]+=1
        min01=min(q for c,q in source)
        candidates=[v for v,h in enumerate(V)if h[2]>0 and S[v]==h[2]]
        assert len(candidates)==1,(i,candidates)
        p=candidates[0];ray=V[p]
        assert ray==[0,0,1]+[-int(t==3) for t in sorted(set(e))]
        assert L[p]==3-k+min01
        neutral=[j for j,v in enumerate(V)if S[j]==v[2] and j!=p]
        assert all(V[j][2]==0 and L[j]>0 for j in neutral)
        sig=E.compressed(reduced)
        if sig not in plans:plans[sig]=directed(reduced)
        links=[]
        for branch in plans[sig]:
            g=branch['gauge']
            key=(sig,json.dumps(branch,sort_keys=True))
            if key not in known:
                known[key]=len(charts)
                charts.append(geometry(reduced,branch))
            index=known[key];bound=pole_bound(reduced,branch);cap=len(branch['order'])+bound
            assert cap<=8,(i,k,cap,branch,e)
            links.append(dict(**branch,chart=index,gamma_poles_max=bound,finite_weight_max=cap))
        output.append(dict(id=i,masks=e,k=k,records=len(rows),count_c_m01=[[c,j,v]for (c,j),v in sorted(source.items())],
             ray_number=p,ray=ray,lmin=L[p],xmin=min01-k,neutral_l=sorted(Counter(L[j]for j in neutral).items()),
             branches=links))
        if i%40==39:
            print(i,len(plans),len(charts),round(time.monotonic()-start,2),flush=True)
            clear()
    assert len(output)==630
    summary=[]
    for ks in ((0,1,2),(0,),(1,2),(1,),(2,)):
        w=[r for r in output if r['k']in ks]
        paths=[s for r in w for s in r['branches']]
        summary.append(dict(k=ks,groups=len(w),rows=sum(t['records']for t in w),branches=len(paths),
             topologies=Counter(t['branches'][0]['method']for t in w),unique_charts=len(set(t['chart']for t in paths)),
             mass_rays=sum(len(charts[t['chart']]['ray_slopes'])for t in paths),
             zero_axes=sum(len(charts[t['chart']]['zero_mass_axes'])for t in paths),
             source_neutral=sum(n for r in w for j,n in r['neutral_l']),
             finite_weight_bounds=Counter(max(t['finite_weight_max']for t in r['branches'])for r in w)))
    files=['v20_RR.jsonl.gz','v20_MRR.jsonl.gz','v20degrees_mellin_RR.json.gz']
    out=dict(scope='RR m=1; all [x^p] Q at fixed b, finite through b^0. d variables on each chart.',
             inputs={p:digest(results/p)for p in files},summary=summary,classes=len(plans),charts=charts,groups=output)
    write(certificate,out)
    print(json.dumps(summary,indent=1));print('saved',digest(certificate),flush=True)
    return out
if __name__=='__main__':collect()
