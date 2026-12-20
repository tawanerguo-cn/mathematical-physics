"""Strict count- and color-preserving join of the primary 7/15 and mixed cuts."""
from v20rfseven_rows import *
from v20input import colors
import sympy as sy
from functools import lru_cache
from v20rfamix_base import rows
P=tuple(range(-7,1))

def table(name):return json.loads((results/(name+'.json')).read_text(encoding='utf8'))
def expand(rows):
    W=defaultdict(lambda:defaultdict(list))
    for c,T in rows:
        for j,v in T.items():
            assert int(j)in P or not sy.sympify(v)
            W[int(c)][int(j)].append(sy.sympify(v))
        if not T:W[int(c)][0].append(sy.S.Zero)
    return {str(c):{str(j):sy.expand(sum(t[j]))for j in P}for c,t in sorted(W.items())}

def external(tag,p,K):
    if cycle(p):return 'v20rfbeam'if tag=='native'else 'v20rfbeam_direct'
    if tag=='native' and p in ((0,1),(0,3),(1,2),(2,3))and not set(K)-{5,7,9}:return 'v20rfbeam_forest'
    if tag=='native' and p in ((0,1),(0,3),(1,2),(2,3)):return 'v20rfbeam_extra'
    if tag in ('S','J') and p in ((0,1),(1,2)):return 'v20rfbeam_'+tag
    return None

def singlet_extra():
    """Use the three finished singlet projections while the other colors run."""
    from v20rfbeam_extra_base import split,orientation
    from v20rfbeam_extra_star import sig
    counts,G=split();G=orientation(G)
    g={k+'_6':v[6]for k,v in G.items()if 6 in v and v[6]}
    assert set(g)=={'01_9_6','01_13_6','23_11_6'}
    star=table('v20rfbeam_extra_star')
    beam=table('v20rfbeam_extra9')['b']
    parts=[]
    for k,x in g.items():
        if k in beam:parts.append((6,beam[k]))
        else:
            assert sig(x)==star[k]['sha256']and not star[k]['audit']['bad']
            parts.append((6,star[k]['b']))
    return dict(b=expand(parts),counts={'6':sum(w[6]for w in counts.values())})
@lru_cache(None)
def expected(branch):
    target=Counter();src=Counter();nreg=Counter()
    if branch=='native':
        for name,v in manifest(1)['groups'].items():
            fn=external(branch,tuple(v['p']),tuple(v['K']))
            for c,n in v['by_color'].items():
                if fn:target[fn,int(c)]+=n
                else:src[name+'.'+str(c)]+=n
    else:
        for I,J,l,V in rows(branch):
            if I!=(7,15):continue
            for c,j,X,D,n,d,r in V:
                p=tuple(i for i,t in enumerate(D)if t<0)
                K=tuple(sorted(set(J)))
                name=tag(p,K)+'.'+str(c)
                fn=external(branch,p,K)
                if r:nreg[name]+=1
                elif fn:target[fn,c]+=1
                else:src[name]+=1
    return src,target,nreg
def collect(branch,partial=False,only=None):
    src,target,nreg=expected(branch)
    src=Counter({k:n for k,n in src.items()if only is None or int(k.split('.')[-1])==only})
    target=Counter({k:n for k,n in target.items()if only is None or k[1]==only})
    needed=sum(src.values())+sum(target.values())
    local={}
    if branch=='native':
        regulated=manifest(1,True)['groups']
        old=table('v20rfseven_native_1')['values']if(results/'v20rfseven_native_1.json').exists()else {}
        for key,r in old.items():
            if only is not None and r['color']!=only:continue
            assert key in src and sum(r['counts'].values())==src[key]
            local[key]=r
    files=['v20rfseven_blocks_'+branch]
    if branch=='native':files.append('v20rfseven_blocks_native_pair')
    if branch=='native':files.extend('v20rfseven_blocks_native_bare'+str(c)for c in (0,1,2,4))
    for stem in files:
        if not (results/(stem+'.json')).exists():continue
        for key,r in table(stem).items():
            if only is not None and r['c']!=only:continue
            assert key in src and key not in local
            assert key==r['name']+'.'+str(r['c'])
            n=sum(r['counts'].values())
            if branch!='native':assert n==src[key]+nreg[key],(key,n,src[key],nreg[key])
            else:
                g=regulated[r['name']]
                expected_count=g['by_color'][str(r['c'])] if 4 in g['p'] else src[key]
                assert n==expected_count,(key,n,expected_count)
            local[key]=r
    covered=set(local)
    if branch=='native'and(results/'v20rfseven_blocks_native_union.json').exists():
        for key,r in table('v20rfseven_blocks_native_union').items():
            if only is not None and r['c']!=only:continue
            c=str(r['c']);cnt=0
            assert key==r['name']+'.'+c
            for n,m in r['components'].items():
                k=n+'.'+c
                assert k in src and k not in covered
                assert regulated[n]['by_color'][c]==m,(k,m)
                covered.add(k);cnt+=src[k]
            assert cnt
            local[key]=r
            src[key]=cnt
    occupied=Counter();missing=sorted({k for k in src if k not in covered and k not in local})
    extra=sorted({k for k,c in target})
    both=[];pole=[]
    for key,r in local.items():
        c=int(key.split('.')[-1])
        occupied[c]+=src[key]
        both.append((c,r['b']));pole.append((c,r.get('rho_minus1',{})))
    for k in extra:
        if (results/(k+'.json')).exists():H=table(k)
        elif only==6 and branch=='native'and k=='v20rfbeam_extra':H=singlet_extra()
        else:missing.append(k);continue
        assert {int(c):n for c,n in H['counts'].items()if only is None or int(c)==only}=={c:n for (f,c),n in target.items()if f==k},k
        for c,n in H['counts'].items():
            if only is not None and int(c)!=only:continue
            occupied[int(c)]+=n;both.append((int(c),H['b'][c]))
    count=sum(occupied.values())
    if not missing:assert count==needed
    if branch=='native':assert needed==(395986 if only is None else (69352,121258,145776,16374,41568,0,1658)[only])
    if partial:return dict(expected=needed,actual=count,by_color=occupied,missing=missing)
    assert not missing,(branch,len(missing),missing[:5])
    if branch=='native'and only in (None,5):
        assert not occupied[5]
        occupied[5]=0
        both.append((5,{}));pole.append((5,{}))
    rho=expand(pole)
    match=table('v20rfseven_residue')if branch=='S'else {}
    for c,V in rho.items():
        for j,t in V.items():assert sy.expand(t-sy.sympify(match.get(c,{}).get(j,0)))==0,(branch,c,j,t)
    W=expand(both)
    return dict(source=branch,scope='K units. All 7,15 and 7,15,15 supports of the indicated branch, no other branches. b=-epsilon. Division by the branch denominator included.',
      N=1,powers=P,counts=dict(sorted(occupied.items())),total_records=count,extra=extra,colors={c:colors[c]for c in occupied},
      b=W,rho_minus1=rho,spectrum_b={c:{j:v/16 for j,v in row.items()}for c,row in W.items()})
def save(name,U):
    p=results/(name+'.json');q=p.with_suffix('.part')
    q.write_text(json.dumps(U,indent=1,default=str)+'\n',encoding='utf8');q.replace(p)
def write_all():
    full=collect('native')
    names=['v20rfseven_color'+str(i)for i in range(7)]
    assert len(set(n.casefold()for n in names))==7
    assert set(full['b'])==set(map(str,range(7)))
    for i,name in enumerate(names):
        c=str(i);single=collect('native',only=i)
        assert single['counts']=={i:full['counts'][i]}
        for key in ('b','rho_minus1','spectrum_b'):
            assert single[key]=={c:full[key][c]}
        save(name,single)
    save('v20rfseven_all',full)
    return full
if __name__=='__main__':
    args=sys.argv[1:]
    if '--color'in args:
        i=int(args[args.index('--color')+1]);ans=collect('native',only=i)
        save('v20rfseven_color'+str(i),ans);print(colors[i],ans['counts'],ans['b'][str(i)])
    elif '--native'in args:write_all()
    elif '--colors'in args:
        for i in map(int,args[args.index('--colors')+1:]):
            ans=collect('native',only=i)
            save('v20rfseven_color'+str(i),ans)
            print(colors[i],ans['counts'],ans['b'][str(i)]['-4'])
    elif '--mix'in args:save('v20rfseven_mix',{k:collect(k)for k in ('S','J','direct')})
    elif '--branch'in args:
        k=args[args.index('--branch')+1]
        assert k in ('S','J','direct')
        r=collect(k)
        save('v20rfseven_mix_'+k,r)
        print(k,r['total_records'],r['counts'])
    else:
        Q0={k:collect(k,True)for k in ('native','S','J','direct')}
        for k,r in Q0.items():print(k,r['actual'],r['expected'],len(r['missing']),r['missing'][:3])
        save('v20rfseven_progress',Q0)

