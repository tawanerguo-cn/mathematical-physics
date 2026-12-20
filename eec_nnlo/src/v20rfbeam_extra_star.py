"""Schwinger evaluation of the remaining single-mask pieces, K units."""
from v20rfbeam_extra_base import split,orientation,pattern,dependence,star,results,json
from v20rfseven import check
from v20rfbeam_pack import run
import argparse,time,gc
from hashlib import sha256
from collections import defaultdict

dst=results/'v20rfbeam_extra_star.json'
def sig(V):
    return sha256(str(sorted(V.items())).encode()).hexdigest()
def jobs(parts):
    out=[]
    for k,G in parts.items():
        if k.endswith('_9'):continue
        deps=dependence(G)
        for c,V in G.items():
            if c not in deps:out.append((len(V),k+'_'+str(c),k,c,V))
    return sorted(out)
def archive():
    return json.loads(dst.read_text(encoding='utf8'))if dst.is_file()else {}
def commit(out):
    tmp=dst.with_suffix('.part')
    tmp.write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
    tmp.replace(dst)

def compute(args):
    counts,parts=split();parts=orientation(parts)
    out=archive()
    for n,name,k,c,V in jobs(parts):
        if args.names and name not in args.names:continue
        if name in out:
            assert out[name]['sha256']==sig(V)
            continue
        start=time.monotonic()
        axis=args.axis if args.axis!='auto' else ('ratio'if k!='12_13' else None)
        if args.axis=='auto' and k=='01_13' and c!=6:axis='scale'
        if axis:
            from v20rfbeam_extra_axis import detail
            D,E,P=detail(k,V,axis,show=args.verbose)
        else:D,E,P=star(k,V)
        assert P
        if args.order:order=tuple(map(int,args.order.split(',')))
        elif args.index is not None:order=P[args.index][1]
        elif axis=='ratio' and k=='23_11':order=(9,2,4,3,0,10)
        else:order=P[0][1]
        assert order in [tuple(path)for _,path,_ in P]
        audit=check(D,E,order)
        print('solve',name,n,len(E),order,audit,flush=True)
        assert not audit['bad']
        z=run(D,E,order,args.verbose,limit=args.limit)
        out[name]=dict(sha256=sig(V),group=k,c=c,records=n,terms=len(E),audit=audit,order=order,b=z,method='Star',axis=axis)
        commit(out)
        print(name,'done',len(out),round(time.monotonic()-start,1),flush=True)
        gc.collect()

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--names',nargs='+')
    a.add_argument('--order')
    a.add_argument('--index',type=int)
    a.add_argument('--limit',type=int,default=6)
    a.add_argument('--axis',default='auto',choices=['auto','ratio','outer','pair','scale'])
    a.add_argument('--verbose',action='store_true')
    a.add_argument('--trace',type=int)
    from v20rfseven_guard import install
    install()
    opt=a.parse_args()
    if opt.trace:
        import faulthandler
        faulthandler.dump_traceback_later(opt.trace,repeat=True)
    compute(opt)

