"""Split the 01,13 rational powers before eliminating x and L2."""
from v20rfbeam_extra_base import *
from v20rfbeam_extra_axis import ratio
from v20rfbeam_extra_star import archive,commit,sig
from v20rfbeam_pack import run
from v20rfseven_leaf import Chart,blend,paths,check,ring,fkey
from v20rfseven_guard import install,usage
import sympy as s
import argparse,time,gc

dst=results/'v20rfbeam_extra_leaf.json'
def leaf(V,part,mode='ratio',survey=False):
    R=Chart((0,1),(13,))
    k=R.R.K.lookup[fkey(sum(ring().gens()[i] for i in (2,7)))]
    G=R.expression(make_input(V))
    counts=Counter(t[k] for t in G)
    assert min(counts)>=-2
    G={t:g for t,g in G.items()if (t[k]>=0 if part=='positive' else t[k]==-int(part))}
    if not G:return None
    if part=='positive':
        B=Chart((1,),(13,))
        D,E,var=B.lean(blend(R,B,G))
    else:
        D,E,var=R.lean(G)
        D,E=ratio(D,E,var,0,7)
        if 'shift'in mode:
            from v20jseven_path import shifted
            D,E=shifted(R.R,D,E)
        if 'scale'in mode:D,E=ratio(D,E,var,2,0)
    P=paths(D,var)
    if 'scale'in mode:P=[t for t in P if 0 in t[1]]
    if survey:
        print(mode,len(E),len(P),P[:4],flush=True)
        return None
    return D,E,P[0][1],counts

def solve(cols,parts,verbose,cutoff,mode='ratio'):
    G=orientation(split()[1])['01_13']
    old=archive()
    out=json.loads(dst.read_text(encoding='utf8'))if dst.exists()else {}
    for c in cols:
        key='01_13_'+str(c)
        V=G[c]
        if key in old:
            assert sig(V)==old[key]['sha256']
            continue
        for part in parts:
            name=key+'_'+part
            if name in out:
                assert out[name]['sha256']==sig(V)
                continue
            t=time.monotonic()
            if mode=='survey':
                for m in ('ratio','shift','scale','shiftscale'):
                    leaf(V,part,m,True)
                continue
            chart=mode if mode!='auto'else ('scale'if part=='1'else 'ratio')
            D,E,order,counts=leaf(V,part,chart)
            a=check(D,E,order)
            assert not a['bad'],a
            print('begin',name,counts,len(E),order,a,usage(),flush=True)
            relation={}
            if part=='2' and c==1 and '01_13_0_2'in out:
                # The two columns agree up to sign after the angular average.
                Z,W,o,_=leaf(G[0],part,chart)
                assert D==Z and order==o and E.keys()==W.keys()
                assert all(not(E[t]+W[t])for t in E)
                assert out['01_13_0_2']['sha256']==sig(G[0])
                ans={j:-s.sympify(x)for j,x in out['01_13_0_2']['b'].items()}
                relation={'01_13_0_2':-1}
            elif part=='positive':
                from v20rfbeam_pack import advance
                ans,=advance(D,[E],order,len(order)+1,verbose,limit=6)
            else:ans=run(D,E,order,verbose,limit=6,cutoff=cutoff)
            out[name]=dict(sha256=sig(V),counts=counts,order=order,audit=a,terms=len(E),relation=relation,mode=chart,
                           b={str(j):str(y)for j,y in ans.items()})
            tmp=dst.with_suffix('.part')
            tmp.write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
            tmp.replace(dst)
            print('saved',name,round(time.monotonic()-t,1),usage(),flush=True)
            gc.collect()
        labels=[key+'_'+q for q in ('positive','1','2')]
        if all(name in out for name in labels):
            vals={j:s.expand(sum(s.sympify(out[a]['b'].get(str(j),'0'))for a in labels))for j in range(-7,1)}
            old[key]=dict(group='01_13',c=c,sha256=sig(V),records=len(V),parts=labels,
                          audit=dict(rays=sum(out[a]['audit']['rays']for a in labels),bad=[]),
                          b=vals,method='Star + beta + ratio')
            commit(old)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--cols',nargs='+',type=int,default=[0,1,2])
    a.add_argument('--parts',nargs='+',default=['2','1','positive'])
    a.add_argument('--verbose',action='store_true')
    a.add_argument('--mode',default='auto',choices=('auto','ratio','shift','scale','shiftscale','survey'))
    a.add_argument('--cutoff',type=int,default=720000)
    opts=a.parse_args()
    install()
    solve(opts.cols,opts.parts,opts.verbose,opts.cutoff,opts.mode)

