"""Locate and audit all truncated angular weights of the fifth deterministic order."""
from v20srr_nested import *
from v20srr_arb import node,event,total,ctx,arb
def run(z):
    N=5;limit=256*np.sqrt(N)
    full=json.loads((ROOT/'results/v20srr_nested_test.json').read_text(encoding='utf-8'))['angles'][z]['next_order']
    hits=[];base=0;corr=np.zeros(3)
    for v in nodes(N):
        w=4*v[:,0]*v[:,1]
        crude=batch(z,v,8)
        sel=np.flatnonzero(abs(crude[:,:3]).max(1)>w*limit*.55)
        if len(sel):
            refined=batch(z,v[sel],24)
            for loc,c in np.argwhere(abs(refined[:,:3])>w[sel,None]*limit):
                j=int(sel[loc]);k=base+j
                with ctx.workprec(560):
                    s,g,m=event(z,N,k)
                    values=total(s)
                    exact=values[c]*g
                    assert exact.rel_one_accuracy_bits()>90
                    assert abs(exact)>256*arb(N).sqrt()
                    approx=refined[loc,c]/w[j]
                    delta=(float(exact)-approx)/(1+abs(approx))
                    corr[c]+=w[j]*(np.clip(approx,-limit,limit)-approx)/full['count']
                    hits.append(dict(index=k,channel=('same','cross','qg')[c],float24=approx,
                                         exact=exact.str(28),scaled_diff=delta))
        base+=len(v)
    assert len(hits)==full['clipped']
    assert np.max(abs(corr))<3.e-6
    assert abs(corr.sum()-(full['finite']['total']-full['unclipped']['total']))<1.e-13
    return dict(hits=hits,total_change=float(corr.sum()),worst_scaled_delta=max(abs(q['scaled_diff'])for q in hits))
if __name__=='__main__':
    out={}
    for z in ('0.5','0.37'):
        q=out[z]=run(z)
        print(z,len(q['hits']),q['total_change'],q['worst_scaled_delta'],flush=True)
        (ROOT/'results/v20srr_peaks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
