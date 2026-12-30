"""Check each g=0 detector result against the corrected conditional angular map."""
from v20jpent_cross import records,Fast,moments2,weights,first,grouped,s
from v20jpent_rw import contract2
from v20jreik_i2_run import load,write
import contextlib,io,time

def replay(gram=0):
    data={}
    for tail in ('','_q','_f','_dbl'):
        data.update(load('v20jreik_i2'+tail+'.json'))
    if gram:
        data=load('v20jreik_i2_gram.json')
        for name,row in load('v20jpent_auditi2.json').items():
            if name.endswith('_11'):data[name]={'FFF':row}
    audit={tag:{}for tag in data}
    for j in (0,2,1):
        start=time.monotonic()
        engine=Fast(j)
        kernel=moments2(j)
        for tag,rhs in data.items():
            E=tuple(map(int,tag.split('_')))
            c='FFF' if 'FFF'in rhs else 'FAA'
            raw={k:v for k,v in records(c,E).items()if k[7]==gram and k[0]==j}
            if not raw:
                assert gram and str((0,2,1)[j] if 13 in E else j) not in rhs[c]
                continue
            with contextlib.redirect_stdout(io.StringIO()):
                x=first(engine,weights(raw,j))
                y=grouped(1,engine,x,False)
                z=grouped(2,engine,y,False)
            t=contract2({(k,g):v for (p,k,g),v in z.items()if v.length()},kernel)
            det=(0,2,1)[j]if 13 in E else j
            ref=rhs[c][str(det)]
            diff={k:s.expand(t[k]-s.sympify(ref[str(k)]))for k in range(-6,2)}
            print('check',tag,c,det,[k for k,v in diff.items()if v],round(time.monotonic()-start,2),flush=True)
            audit[tag][det]=dict(color=c,difference=diff)
        engine.clear()
    write('v20jreik_i2_cross'+('_gram' if gram else '')+'.json',audit)
    assert all(not any(r['difference'].values())for d in audit.values()for r in d.values())

if __name__=='__main__':
    import sys
    replay(int('gram' in sys.argv))


