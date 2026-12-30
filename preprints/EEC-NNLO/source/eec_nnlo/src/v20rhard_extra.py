"""The 99 no-mask-3 groups outside the uncovered connected ledger set."""
from v20rhard_adjacent import *
from v20rhard_tidy import tidy
from v20rhard_finish import save
from v20input import colors
def extras():
    with (results/'v20ledger_index.csv').open(encoding='utf8')as f:
        L={int(r['i']):dict(e=tuple(map(int,r['masks'].split())),count=int(r['records']),owner=r['owner'],topology=r['topology'])for r in csv.DictReader(f)}
    G=connected();A={i:v for i,v in L.items()if i not in G and 3 not in v['e']}
    assert len(A)==99
    return A
def extra_path(k):return results/f'v20rhard_extra_{k}.json'
def clusters():
    E=extras();T=defaultdict(list);plans0={}
    for i,r in E.items():
        T[r['owner'],r['topology'],reduced(r['e'])[0]].append(i)
    for key,ids in T.items():
        k=min(ids);ref=compressed(E[k]['e'])
        members={}
        for i in ids:
            e=E[i]['e']
            members[i]=min((permute(e,p),p)for p in PERMS if compressed(permute(e,p))==ref)
        plans0[k]=dict(owner=key[0],topology=key[1],members=members)
    return plans0
def directions(e):
    choices=[]
    for gauge in (4,3,2):
        C=chart(e,gauge);v,diag=fullorder(C['polys'],C['active'],True,24,8)
        if v and v[0]==0:
            choices.append(dict(kind='direct',gauge=gauge,cost=v[1],order=v[3]))
            if v[1]<=4:break
    if not choices or min(u['cost']for u in choices)>20:
        for gauge in (4,3,2):
            for cost,branches in options(e,gauge):
                choices.append(dict(kind='adjacent',gauge=gauge,cost=cost,branches=branches))
            if choices and min(u['cost']for u in choices)<=16:break
    return min(choices,key=lambda t:t['cost'])if choices else None
def getplan(refresh=False):
    p=results/'v20rhard_extra_plan.json'
    if p.exists()and not refresh:return {int(i):u for i,u in json.loads(p.read_text(encoding='utf8')).items()}
    P=clusters();selected={}
    for k,z in P.items():
        e=z['members'][k][0];choice=directions(e)
        selected[k]=choice
        print(k,e,len(z['members']),choice['cost']if choice else None,flush=True)
    save(p,selected);return selected
def source_input(keys):
    OR=clusters();which={j:key for key in keys for j in OR[key]['members']}
    raws=defaultdict(lambda:defaultdict(list));info=defaultdict(list)
    for i,e,L in data(which):
        key=which[i];e1,p=OR[key]['members'][i];idx=positions(p)
        cs=Counter(q[0]for q in L);nc=Counter()
        assert e1==permute(e,p)
        for c,j,m,a,b in L:
            if m[0]!='0':continue
            nc[c]+=1
            raws[key][e1,c].append((c,j,''.join(m[k]for k in idx),a,b))
        info[key].append(dict(i=i,e=e,p=p,count=dict(cs),used=dict(nc)))
    return raws,info
def direct(X,gauge,order,show=False):
    data0=[];s=0;D=None
    for (e,c),T in X.items():
        C=Ordinary(e,gauge)
        if D is not None:assert C.D==D
        D=C.D
        U,t=C.expression(T)
        if U:s=max(s,t);data0.append((c,U,t))
    combined=defaultdict(lambda:defaultdict(Poly))
    for c,U,t in data0:
        for k,v in U.items():combined[c][k]+=v.left_shift(s-t)
    B={c:{m:p for m,p in U.items()if p}for c,U in combined.items()}
    H,prof=cautious(D,B,s,order,False,show,tidy)
    ans={str(c):{str(j):str(v)for j,v in sorted(G.items())}for c,G in sorted(H.items())}
    return ans,[dict(plan=dict(order=order),explicit=s,fused=False,profile=prof)]
def evaluate(k,q,rows0,info,z,show=False):
    start=time.monotonic();ctx.cap=max(ctx.cap,18)
    gauge=q['gauge'];X={h:numerator(h[0],v,0,gauge)for h,v in rows0.items()}
    if not X:ans,branches={},[]
    elif q['kind']=='direct':ans,branches=direct(X,gauge,q['order'],show)
    else:ans,branches=solve_adjacent(X,q['branches'],gauge,tidy,show)
    return dict(key=k,gauge=gauge,owner=z['owner'],topology=z['topology'],members=info,
                branches=branches,b=ans,seconds=round(time.monotonic()-start,3))
def run_extra(keys=None,show=False):
    P=getplan();OR=clusters()
    if keys is None:keys=sorted((i for i in P if P[i]and not extra_path(i).exists()),key=lambda k:(P[k]['cost'],k))
    R,I=source_input(keys);t0=time.monotonic()
    for m,k in enumerate(keys):
        trace('extra',k)
        ans=evaluate(k,P[k],R.pop(k,{}),I[k],OR[k],show)
        save(extra_path(k),ans)
        print('extra',m,k,len(ans['members']),len(ans['b']),ans['seconds'],round(time.monotonic()-t0,1),flush=True)
        cacheclear();gc.collect()
if __name__=='__main__':
    if '--scan'in sys.argv:getplan(True)
    elif len(sys.argv)>1:run_extra(list(map(int,sys.argv[1:])),True)
    else:run_extra()
