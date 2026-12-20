"""Compute each distinct pentagon contraction once and check the color relations exactly."""
from v20rvjet_bpoly import *
def proportional():
    done={}
    for c,E in jp.families():
        raw=jp.raws()[c,E]
        u=raw.leading_coefficient()
        key=E,str(raw/u)
        if key not in done:done[key]=(c,u)
        d,v=done[key]
        assert raw*v==jp.raws()[d,E]*u
        yield c,E,d,u/v
def solve(which):
    t=time.time()
    L=[row for row in proportional()if which=='all' or (which=='easy')==easy(*row[:2])]
    for flip in (0,1):
        for j in (2,1,0):
            op=PolyBox(j,flip)
            for c,E,d,q in L:
                if (13 in E)!=flip:continue
                if j==2 and E in ((3,9,11),(5,9,13)):continue
                tag=word(c,E)
                if path(tag,j).exists():continue
                if c==d:
                    D=calc(c,E,j,op)
                else:
                    V=readstash(word(d,E),j)
                    D={((),k,g):v*q for (k,g),v in V.items()}
                assert all(v.valuation()>=1 for v in D.values()if v.length()),(c,E,j)
                if path(tag,j).exists():compare(D,tag,j)
                else:stash(tag,j,D)
                print('done',c,E,j,round(time.time()-t,1),flush=True)
            op.clear()
if __name__=='__main__':
    for which in sys.argv[1:]or ['easy','hard']:
        solve(which)
        if which!='easy':
            from v20rvjet_bcollision import special_cases
            special_cases()
        results_for(which)

