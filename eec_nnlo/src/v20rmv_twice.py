"""Independent five-ray evaluation of the three nontrivial box projections."""
from v20rmv_pinch import cached,groups,mask,faces,parent,reduce0,packface,guard,status,dest,cacheclear,push,os,s,json,sys,gc,defaultdict
from v20r00_chart import order
from v20rayaudit import audit
from v20rfp68_box import Triangle
from v20rmv_pinch import best
from v20rfpent65_push import fixed
from functools import lru_cache
@lru_cache(None)
def choose(side,E):
    plans=[]
    for j in range(3):
        D=Triangle(side,j,E).D
        K=frozenset(k for k in D if len(k)>1)
        O=order(K,tuple(range(5)))or order(K,tuple(range(5)),False,True)
        if O:
            path,cost=O
            from math import prod
            plans.append((prod(cost),cost,j,path))
    return min(plans)if plans else None

def trial(i,c,k,mode='tri',n=0):
    N,E=list(groups())[i];assert mask(N,k)in ((0,1,5,15),(0,5,13,15))
    data=cached(N,E,i)
    sub={u:v for u,v in data.items()if u[0]==c};del data
    C=reduce0(N,parent(N,sub,n),k)
    p=dest/f'{i}_{c}_{n}_{k}.json'
    assert mode in ('direct','tri')
    ans=defaultdict(int);profile=[]
    for w in ((0,)if mode=='direct'else (0,1)):
        if mode=='direct':
            _,_,piv,axes=best(mask(N,k),E)
            D,T=packface(N,E,k,C,piv)
        else:
            EE=E if k==1 else tuple(27-g for g in E)
            plan=choose(w,EE)
            if not plan:raise NotImplementedError((i,c,k,w,EE))
            _,cost,j,axes=plan
            U=Triangle(w,j,EE)
            D=U.D
            T=U.pack(C,k,w)
            if T:
                rays=audit(D,T,list(axes),False)
                bad=[(r,a,h)for r,a,h in rays if not a and h<=0]
                assert not bad,bad
        status('twice',mode,i,c,k,w,len(T),axes)
        val,h=fixed(D,T,axes)
        for l,v in val.items():ans[int(l)]+=s.sympify(v)
        profile.append([w,axes,h])
        del D,T;cacheclear();gc.collect()
    R={str(l):str(x)for l,v in ans.items()if(x:=s.expand(v))}
    f=dest/f'{i}_{c}_{n}_{k}_{mode}.json'
    f.write_text(json.dumps([R,profile])+'\n',encoding='utf8')
    if p.exists():
        B=json.loads(p.read_text(encoding='utf8'))[0]
        assert all(not s.expand(s.sympify(B.get(j,0))-s.sympify(R.get(j,0)))for j in set(B)|set(R)),(R,B)
        status('match',p.name,mode,R)
    else:
        p.write_text(json.dumps([R,{mode:profile}])+'\n',encoding='utf8')
        status('done',p.name,mode,R)
    return R
if __name__=='__main__':
    guard(880)
    os.environ['RMV_HORNER']='1'
    for job in sys.argv[1:]:
        if job=='plan':
            for e in ((13,),(14,)):
                for w in (0,1):status('choice',e,w,choose(w,e))
        else:
            i,c,k,mode=job.split(',')
            trial(int(i),int(c),int(k),mode)
