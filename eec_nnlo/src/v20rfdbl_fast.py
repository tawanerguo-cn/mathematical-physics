"""Compute all remaining one-triple pinches with common-denominator compression."""
from v20rfdbl_one import *
from v20rfpush import run as push
from v20rayaudit import audit
from sympy import expand,sympify,Rational

def compute_fast(key,V,show=False):
    c,I,p,J=key
    D,E,order,signed=prepare(key,V)
    rays=audit(D,E,list(order),False)
    bad=[v for v in rays if v[1]==0 and v[2]<=0]
    if bad:raise ValueError((key,bad))
    raw=push(D,E,order,show)
    return dict(color=colors[c],I=I,p=p,J=J,count=len(V),order=order,signed=signed,
                ray_count=len(rays),bad_rays=bad,b=raw)

def batch(N,indices,show=False,verify=False):
    st=monotonic()
    G=groups(N);ratios=proportional(G)
    print('ratios',ratios,flush=True)
    for i,(key,V)in enumerate(G.items()):
        if indices and i not in indices:continue
        tag='one_'+str(i)
        if not verify and filename(N,tag).exists():continue
        print('start',i,key,len(V),flush=True)
        if i in ratios and filename(N,'one_'+str(ratios[i][0])).exists():
            ref,q=ratios[i]
            out=load(N,'one_'+str(ref))
            out.update(color=colors[key[0]],proportional_to=ref,ratio=str(q))
            out['b']={k:str(expand(sympify(v)*Rational(str(q))))for k,v in out['b'].items()}
        else:
            out=compute_fast(key,V,show)
        if verify:
            old=load(N,tag)
            assert old['b']==out['b'],(i,old['b'],out['b'])
            save(N,tag+'_fast',out)
        else:save(N,tag,out)
        print('done',i,out['b'].get('-3','0'),round(monotonic()-st,2),flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('N',type=int)
    p.add_argument('indices',nargs='*',type=int)
    p.add_argument('--show',action='store_true')
    p.add_argument('--verify',action='store_true')
    args=p.parse_args()
    batch(args.N,args.indices,args.show,args.verify)

