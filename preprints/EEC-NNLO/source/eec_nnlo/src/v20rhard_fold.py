"""Fuse detector powers before divided differences over repeated pair masks."""
from v20rhard_scan import *
from itertools import product
def blocks(e):
    s,p,h=group(e)
    return [tuple(k for k in p if k&28==q)for q in sorted(set(k&28 for k in p))]
def knots(e):
    return product(*blocks(e))
def fold(e,P,gauge=4,wfirst=True,tri='H'):
    s,p,h=group(e);B=blocks(e)
    g=ring().gens();I=P+h
    m=len(I)
    w=g[2+m]
    o=ring().constant(1)
    legs=[i for i in range(2,5)if i!=gauge]
    r=dict(zip(legs,g));r[gauge]=o
    R=sum(r.values())
    t=dict(zip(I,g[2:]))
    H=o+sum(t[j]for j in h)if tri=='H'else o
    for j in P:t[j]*=H
    def U(i,j):return o+sum(t[k]for k in I if k>>i&1 and k>>j&1)
    D=sum(r[i]*prod(U(i,j)for j in r if i!=j)for i in r)
    A,G=[R+sum(t[k]*sum(r[i]for i in r if k>>i&1)for k in I if k>>j&1)for j in (0,1)]
    single=any(k&3==3 for k in s)
    extra=single or any((u&3)in(0,3)and (u^3)in L for u,L in zip(P,B))
    E=[sum(r[i]for i in vset(L[0]))for L in B if len(L)>1]
    if not wfirst and not extra:
        F=[R,A,G,D,H]+E;active=tuple(range(m+2))
    else:
        F=[R,A+w*G,D,H]+E+([1+w]if extra else []);active=tuple(range(m+3))
    return dict(keys=I,legs=legs,active=active,r=r,factors=F,polys=getset(F))
def scan_one(e,P):
    best=None
    for t in ('H','none')if any(k>=28 for k in e)else ('H',):
        for w in (False,True):
            for g in (4,3,2):
                d=fold(e,P,g,w,t)
                v,c=fullorder(d['polys'],d['active'],True,18,8)
                item=pack(v,c,g,('fuse'if len(d['active'])==len(d['keys'])+3 else 'unfuse')+'_'+t)
                if not best or key(item)<key(best):best=item
                if v and v[0]==0:return item
    return best
def runfold():
    T=json.load(open(results/'v20rhard_scan.json',encoding='utf8'))
    cache={};stats=Counter()
    for i,r in T['rows'].items():
        if r['kind']!='unresolved':continue
        e=r['masks'];found=[]
        for P in knots(e):
            k=(P,compressed(e))
            if k not in cache:cache[k]=scan_one(e,P)
            found.append(dict(knots=P,**cache[k]))
        r['fold']=found;stats.update(x['kind']for x in found)
        print(i,[(x['knots'],x['kind'])for x in found if x['kind']!='MZV'],stats,flush=True)
        cacheclear();gc.collect()
    (results/'v20rhard_fold.json').write_text(json.dumps({'summary':dict(stats),'rows':{i:r for i,r in T['rows'].items()if 'fold'in r}},indent=1)+'\n',encoding='utf8')
if __name__=='__main__':runfold()
