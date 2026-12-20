"""Final arithmetic for p=(0,1,2), with the resonant Y=0 sector."""
from v20jbeam_move import *
from v20ray import projector

def fmat(t):return Mat([[int(x)for x in row]for row in t.tolist()])

def solve(reuse=False):
    raw={}
    for check in (False,True):
        for ((i,k),j,l),v in make_rows(reuse,check).items():
            assert not v[0]
            raw[(check,i,k),j,l]=v[1:]
    F=coupled(push(moving()))
    C=initial(F)
    P,D,d=projector(fmat(F[0]))
    assert d==2
    groups=result(F,raw,C,drazin=(P,D))
    ref={r['col']:[s.sympify(t)for t in r['b'].values()]for r in json.loads(
        (results/'v20jbeam_02.json').read_text(encoding='utf8'))['rows']if r['id']==72}
    out={};cross={}
    for (test,c,k),row in sorted(groups.items()):
        if test:
            cross[c]=row
            assert row==ref[c],(c,[s.expand(x-y)for x,y in zip(row,ref[c])])
        else:out[c,k]=row
    assert len(out)==len(cross)==3
    save((0,1,2),out)
    (results/'v20jbeam_move_check.json').write_text(json.dumps(
        dict(scope='p=(0,2), J=(9,), id=72 via D03/D03',b=cross),indent=1,default=str)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    solve('--reuse' in sys.argv)
