"""Universal x=0 cancellation in each of the four physical spin columns."""
from v20ab_residue_check import res,rows,ker,A,B,u,S,x
from v20ab_ppglobal import run as primary
def check():
    out=0
    for part in ('q','g'):
        for d,b in zip(rows(part,True,True),ker.born(S,A,B,u)):
            q={name:res(v*x**2 if part=='g' else v) for name,v in d.items()}
            if part=='q':
                assert not (S*q['const']+3*b).n
                assert not (q['L24']-q['S4']/(1-A-u)).n
                assert not (q['L26']+q['S6']/B).n
                assert not q['J4161'].n
            else:
                assert not (q['L23']+q['L24']).n and not (q['L26']+q['L27']).n
                assert all(not v.n for name,v in q.items() if not name.startswith('L'))
            out+=1
    print('physical spin columns',out)
    return out
if __name__=='__main__':primary();check()
