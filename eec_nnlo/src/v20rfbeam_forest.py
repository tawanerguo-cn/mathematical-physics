"""Mutually exclusive descendants with one inner angular pole. K convention."""
from v20rfbeam import (display,reduce,save,load,path,colors,fingerprint,s,powers,
                      evaluate_block,Counter,defaultdict,json,time,argparse,gc,degree)
from v20rfbeam_core import b,one,Q
from v20rfamix_base import rows,denominator
from v20rfseven_rows import manifest,read

patterns=((0,1),(0,3),(1,2),(2,3))
def source(tag):
    if tag=='forest':
        for name,q in manifest(1)['groups'].items():
            p=tuple(q['p'])
            if p not in patterns or set(q['K'])-{5,7,9}:continue
            assert len(q['K'])<=1
            for i,I,J,c,L in read(name,1):
                yield (i,I,J,p,c),L
    else:
        assert tag in ('S','J')
        for idx,(I,J,l,V)in enumerate(rows(tag)):
            if I!=(7,15):continue
            items=defaultdict(list)
            for c,j,X,D,u,v,r in V:
                if r:continue
                p=tuple(i for i,x in enumerate(D)if x<0)
                if p not in ((0,1),(1,2)):continue
                assert degree(I,J,X)==-l==-1
                items[p,c].append((j,X,D,u,v,r))
            for (p,c),L in items.items():yield (idx,I,J,p,c),L

def allgroups(tag):
    z=list(source(tag))
    assert len({display(k)for k,L in z})==len(z)
    if tag=='forest':
        assert sum(len(L)for k,L in z)==57905
        assert {p for (i,I,J,p,c),L in z}==set(patterns)
    return {display(k):(k,L)for k,L in sorted(z,key=lambda p:(len(p[1]),p[0]))}

def run(tag,names=None,verbose=False):
    groups=allgroups(tag)
    prefix='_'+tag+'_rows'
    rec=load(prefix)if path(prefix).exists()else {}
    assert set(rec)<=groups.keys()
    print(tag,len(groups),sum(len(t)for k,t in groups.values()),flush=True)
    for name,(k,t)in groups.items():
        if names and name not in names:continue
        sig=fingerprint(k,t)
        if name in rec:
            assert rec[name]['input_sha256']==sig
            continue
        start=time.monotonic()
        stats,L=reduce(k,t,1,verbose=verbose)
        rec[name]=dict(key=k,**stats,input_sha256=sig,rows=L)
        save(prefix,rec)
        print(tag,len(rec),name,len(t),stats['kind'],len(L),stats['min_order'],round(time.monotonic()-start,1),flush=True)
        gc.collect()
    return rec

def assemble(tag):
    rec=load('_'+tag+'_rows')
    groups=allgroups(tag)
    assert set(rec)==set(groups),sorted(set(groups)-set(rec))
    values={}
    for kind in ('tri','moving'):
        values.update(evaluate_block(kind,rec))
    fac=one if tag=='forest'else one/denominator(tag,b,0)
    def adjusted(L):
        return [s.expand(sum(L[i-j]*s.Rational(str(fac[j]))for j in range(i+1)))for i in range(len(L))]
    result={};counts=Counter();totals=defaultdict(lambda:[s.S.Zero]*8)
    for name,row in rec.items():
        assert row['input_sha256']==fingerprint(*groups[name])
        c=row['key'][-1]
        V=adjusted(values.get(name,[s.S.Zero]*8))
        counts[c]+=row['source_rows']
        for j,x in enumerate(V):totals[c][j]+=x
        result[name]=dict(key=row['key'],count=row['source_rows'],b=dict(zip(powers,V)))
    final={c:dict(zip(powers,map(s.expand,v)))for c,v in sorted(totals.items())}
    x=s.Symbol('b')
    obj=dict(scope='Open bare RR four-collinear z^(3 b), b=-epsilon. K units. Separate from v20rfbeam and all other descendants.',
             source=tag,powers=powers,denominator=str(1 if tag=='forest'else s.expand(denominator(tag,x,0))),
             total_records=sum(counts.values()),counts=counts,colors={c:colors[c]for c in counts},
             b=final,spectrum_b={c:{p:v/16 for p,v in row.items()}for c,row in final.items()},by_group=result)
    save('_'+tag,obj)
    print(tag,counts,'done',flush=True)
    return obj

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('tag',choices=('forest','S','J'))
    ap.add_argument('--names',nargs='+')
    ap.add_argument('--verbose',action='store_true')
    ap.add_argument('--assemble',action='store_true')
    opt=ap.parse_args()
    if not opt.assemble:run(opt.tag,opt.names,opt.verbose)
    if not opt.names or opt.assemble:assemble(opt.tag)

