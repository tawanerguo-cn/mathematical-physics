"""Exercise the general-N source and integrator on a tripled recoil denominator."""
from v20rfbeam import Counter,save,display,reduce,evaluate_block,powers,fingerprint
from v20rfbeam_source import expanded

def sample():
    counts=Counter();groups=0;chosen=None
    for k,L in expanded(2):
        idx,I,J,p,c=k
        counts[c]+=len(L);groups+=1
        if len(J)==3 and J[0]==J[1]==J[2] and J[0] in (9,13):
            if chosen is None or len(L)<len(chosen[1]):chosen=k,L
    assert chosen
    k,L=chosen;name=display(k)
    print(groups,counts,k,len(L),flush=True)
    stats,row=reduce(k,L,2,verbose=True)
    rec={name:dict(key=k,**stats,rows=row,input_sha256=fingerprint(k,L))}
    v=evaluate_block(stats['kind'],rec)
    assert name in v and any(v[name])
    obj=dict(order=2,angular_power='1+3*b',scope='Projected cycles only, K normalization. One group evaluated, no subtotal.',
             source_counts=counts,source_groups=groups,selected=rec,b=dict(zip(powers,v[name])))
    print(obj['b'],flush=True)
    save('_2_sample',obj)

if __name__=='__main__':sample()

