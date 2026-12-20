"""Insert D13/D13 into every two-pole row. Compare two different integral reductions.
Also include the independent FFf reference group with D13 only.
"""
from v20jbeam3_exact import *

def run():
    sub=data()
    key=((7,15),(3,),(5,))
    sub[key]=[(k,X,D,v,1000+i)for k,X,D,v,i in cases(3)[key]]
    H=mid(sub)
    F=final_system()
    t=reduce_y(H,F)
    got=result(F,t)
    base=json.loads((results/'v20jbeam.json').read_text(encoding='utf8'))
    wanted={int(idx):[s.S.Zero]+list(map(s.sympify,vals)) for idx,vals in base['by_group_b'].items()}
    ray=json.loads((results/'v20jetline_7_FFf.json').read_text(encoding='utf8'))
    ref,=[x['b']for x in ray['rows'] if x['edges']==[3]and x['id']==68]
    wanted[1068]=[s.sympify(ref.get(str(k),0))for k in range(-5,2)]
    assert set(got)==set(wanted)
    diff={idx:[s.expand(x-y) for x,y in zip(got[idx],wanted[idx])]for idx in got}
    print('checks',diff,flush=True)
    assert not any(any(t)for t in diff.values())
    out=dict(scope='D13/D13 check FAf p02 plus independent FFf group 68 p3 from v20jetline_7_FFf.',
        powers=list(range(-5,2)),zero_differences=diff,compared=got)
    (results/'v20jbeam_cross.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':run()
