"""Join disjoint raw four-parton graph sectors only. No four-body UV added."""
from collections import Counter,defaultdict
from pathlib import Path
import json,gzip
import numpy as np
from v19rv import files,load,components,root
from v20vvbulk_run import read,colors,evaluate_connected

def partition():
    def ids(name):
        with gzip.open(root/'results'/(name+'.json.gz'),'rt',encoding='utf-8') as f:
            rows=json.load(f)['ids']
        return {(src,i):(c,tuple(k)) for src,i,c,k in rows}
    one,two=ids('v20vvbulk_terms'),ids('v20vvbulk_tri')
    assert len(one)==417 and len(two)==224 and not (one.keys()&two.keys())
    stats=defaultdict(Counter)
    groups=defaultdict(list)
    for src,name in files.items():
        for i,(c,e,M,tt)in enumerate(load(name)['rows']):
            if M[-1].bit_count()<2:continue
            k=tuple((a^b).bit_count()for a,b in zip(M,M[1:]))
            if len(components(e,M))>1:group='isolated'
            elif k in ((2,),(3,),(1,1)):group='single'
            elif k in ((1,2),(2,1),(1,3),(3,1)):group='two'
            elif k==(2,2):group='three_missing'
            elif len(k)==3:group='box_missing'
            elif len(k)==4:group='pentagon_missing'
            else:raise ValueError(k)
            if group=='single':assert one.pop((src,i))==(c,k)
            if group=='two':assert two.pop((src,i))==(c,k)
            stats[group][c]+=1
            groups[group].append([src,i,c,list(k)])
    assert not one and not two
    assert {k:len(v)for k,v in groups.items()}==dict(isolated=304,single=417,two=224,
              three_missing=22,box_missing=474,pentagon_missing=226)
    return dict(source_files=files,group_counts=stats,rows=groups)

def evaluate(z,n=14,level=1):
    """Compute 945 raw rows, all pairs. Return 6 colors x 7 powers, b^-6..b^0."""
    from v20rv_eval import evaluate as isolated
    old=isolated(z,level=level)
    out=np.array([old[c]for c in colors],float)
    out[:,2:]+=evaluate_connected(z,n)
    return out

def assemble():
    scope=partition()
    (root/'results'/'v20vvbulk_partition.json').write_text(json.dumps(scope,separators=(',',':'))+'\n',encoding='utf-8')
    old=read('v20rv_wanswer')['all_1plus3']
    one=read('v20vvbulk_angles')['points']
    two=read('v20vvbulk_tri_angles')['points']
    points={}
    for z in ('0.25','0.5','0.75'):
        iso=np.array([old[z][c]for c in colors],float)
        A,B=one[z],two[z]
        u=np.array(A['high'])
        prev=np.array(A['middle'][0])
        t=np.array(B['high'])
        alt=np.array(B['low'])
        order=13
        name='v20vvbulk_refine'+(''if z=='0.5' else '_'+z.replace('.',''))
        if (root/'results'/(name+'.json')).is_file():
            ref=read(name)
            assert ref['z']==z
            alt,t=t,np.array(ref['high'])
            order=ref['triangle_config'][0]
        out=iso.copy();out[:,2:]+=u+t
        ref=np.array(read('v4ledger')['points'][z]['RV_blocks']['Fff'],float)*[1,-1,1,-1,1]
        assert max(abs(out[5,2:]-ref))<.005
        points[z]=dict(n_single=18,n_two=order,connected_641=(u+t).tolist(),partial_945=out.tolist(),
                       delta_single=(u-prev).tolist(),delta_two=(t-alt).tolist(),Fff_reference=ref.tolist(),
                       Fff_signed_gap=(out[5,2:]-ref).tolist())
    return dict(scope='Raw RV only, Born-normalized open angle dz, b=-epsilon. No four-body UV. Values are finite truncations.',
                colors=colors,partial_945_powers=list(range(-6,1)),connected_641_powers=list(range(-4,1)),
                pairs_total=10002,pairs_included=5670,pairs_missing=4332,points=points)
if __name__=='__main__':
    tab=assemble()
    (root/'results'/'v20vvbulk_partial.json').write_text(json.dumps(tab,indent=2)+'\n',encoding='utf-8')
    for z,p in tab['points'].items():print(z,np.array(p['partial_945'])[:,-1],flush=True)
