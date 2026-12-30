"""Exact group coverage and flatness tests, plus the independent inner quadratures."""
from v20jbeam_colors_total import *
from v20jbeam_move import moving,push

def test():
    obj=combine()
    assert json.loads(json.dumps(obj,default=str))==table('colors')
    assert [obj['total'][x]['count']for x in names]==[324,578,1131]
    assert [sum(r['count']for r in obj['rows']if r['edges']==p)for p in [[0,2],[0,2,3],[0,1,2]]]==[1006,852,175]
    A,B,C,H,J=moving()
    for x,y in [(A,H+C),(B,J+C),(A,J),(B,H),(C,H+A),(C,J+B)]:
        assert x*y==y*x
    E=push(moving())
    assert all(m.shape==(16,16)for m in E)
    diag=table('colors_check')
    assert diag['precision']>=17
    assert sum(v['count']for v in diag['gauss'])==99
    assert max(v[k]for v in diag['moving']for k in ('dt_abs','dy_abs','ws_abs'))<1.e-11
    assert max(v['max_abs']for v in diag['gauss'])<1.e-11
    print('v20jbeam three colors, 2033 records, 36 groups, 21 exact cross checks OK')
if __name__=='__main__':test()
