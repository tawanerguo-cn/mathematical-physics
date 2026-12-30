"""Exact radial logs vs fast local averages and additional deterministic order."""
from v20srr_nested import *
from v20srr_arb import arb,ctx,node,total,cast
from v20sing_radial import examples

def exact_tests():
    checks=[]
    old=json.loads((ROOT/'results/v20sing_radial.json').read_text(encoding='utf-8'))['samples']
    with ctx.workprec(480):
        for (args,s),oldrow in zip(examples(),old):
            h=total(cast(s))
            refs=[arb(oldrow['channels'][c]['value'])for c in CHANNELS]
            deltas=[float(abs(v-q))for v,q in zip(h,refs)]
            assert max(deltas)<1.e-59
            checks.append(dict(inputs=args,abs_delta=deltas))
    return checks

def local(z,ref):
    data=next(nodes(1))
    rec={}
    with ctx.workprec(240):
        baseline=np.array([float(arb(ref['values'][c]).mid())for c in CHANNELS])
    for n in (16,24,40,64):
        a=batch(z,data,n)
        v=a[:,:3].mean(0)
        rec[n]=dict(value=v.tolist(),abs_diff=abs(v-baseline).tolist())
    assert max(rec[40]['abs_diff'])<1.e-9
    return rec

def study():
    verified=exact_tests()
    data=dict(radial=verified,angles={})
    for row in json.loads((ROOT/'results/v20srr_arb.json').read_text(encoding='utf-8')):
        z=row['z']
        check=local(z,row)
        print('exact check',z,check[40],flush=True)
        extra=evaluate(z,5,n=24)
        print('next',z,extra,flush=True)
        data['angles'][z]=dict(check=check,next_order=extra)
        (ROOT/'results/v20srr_nested_test.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':study()
