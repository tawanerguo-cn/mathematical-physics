"""The hard-loop 01515 four-line chains are the third pentagon boundary without its IBP coefficient."""
from v20rmv_twice import *
from v20rmv_hard import results,colors
def solve(i):
    N,E=list(groups())[i];assert N==(0,1,5,15)
    EE=tuple(27-g for g in E)
    ids=[g for g,*_ in groups()[N,E]]
    T=cached(N,E,i)
    plans=[choose(w,EE)for w in (0,1)]
    status('raw',i,len(T),plans)
    if i==45:
        old=json.loads((results/'v20r00_parts_45_-1.json').read_text(encoding='utf8'))['parts']if (results/'v20r00_parts_45_-1.json').exists()else {}
    else:old={}
    out=[];profile=[]
    for n in range(min(k[1][0]for k in T),1):
        for c in sorted(set(k[0]for k in T if k[1][0]<=n)):
            sub={u:v for u,v in T.items()if u[0]==c and u[1][0]<=n}
            C=None;ans=defaultdict(int)
            for w,(cost,_,j,axes)in enumerate(plans):
                t=dest/f'box{i}_{c}_{n}_{w}.json'
                if not t.exists():
                    if C is None:C={(3,a):v for a,v in parent(N,sub,n).items()}
                    U=Triangle(w,j,EE)
                    V=U.pack(C,3,w)
                    if V:
                        rays=audit(U.D,V,list(axes),False)
                        bad=[(r,a,h)for r,a,h in rays if not a and h<=0]
                        assert not bad,bad
                    status('boundary',i,c,n,w,len(V),axes)
                    val,h=fixed(U.D,V,axes)
                    t.write_text(json.dumps([val,h])+'\n',encoding='utf8')
                    del U,V;cacheclear();gc.collect()
                val,h=json.loads(t.read_text(encoding='utf8'))
                for l,v in val.items():ans[int(l)]+=s.sympify(v)
                profile.append([c,n,w,axes,h])
            R={l:s.expand(q)for l,q in ans.items()if s.expand(q)}
            ck=colors[c]+'_'+str(n)
            if ck in old:
                ref={int(j):s.sympify(y)for _,_,_,j,y in old[ck]}
                assert all(not s.expand(R.get(j,0)-ref.get(j,0))for j in set(R)|set(ref)),(R,ref)
                status('matched',i,ck)
            out.extend([colors[c],n,0,j,str(q)]for j,q in R.items())
            status('done',i,c,n,R)
        obj=dict(N=N,E=E,plan=plans,ids=ids,limit=n,terms=sorted(out),profiles=profile)
        path=results/f'v20rmv_00_{i}_{n}.json'
        path.write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    guard(880)
    for i in map(int,sys.argv[1:]):solve(i)
