"""Bare only. Preserve spurious higher poles instead of silently discarding them."""
from v8six import *
def read(name):return json.loads((ROOT/'results'/('v8six_'+name+'.json')).read_text())
def five(a):return np.array([0.]*(5-len(a))+a,float)
def join():
    prev=json.loads((ROOT/'results/v7ward_join.json').read_text())
    base=five(next(t for t in prev['points']if float(t['z'])==.5)['combined112'])
    assert sorted(map(tuple,prev['remaining']))==old.residual()[:6]
    ans={}
    for i,j in old.residual()[:6]:
        tag=f'{i}_{j}'
        name={'2_3':'2_3','1_4':'max'}.get(tag,'dual_'+tag)
        r=[x for x in read(name)['runs']if float(x['z'])==.5]
        if tag=='1_4':r=[x for x in r if x['N']<=18]
        h=five(r[-1]['values']);l=five(r[-2]['values'])
        ans[tag]=dict(file=name,N=r[-1]['N'],previous=r[-2]['N'],values=h.tolist(),previous_values=l.tolist(),change=(h-l).tolist())
    bare=sum((np.array(d['values']) for d in ans.values()),base)
    return dict(note='Preliminary. Bare 12,21 PP FAf CDR Born only. No claims of IR cancellation. Five columns from epsilon^-4 to finite. The 112 input and 2_3 start at epsilon^-3 in the imported tables. Higher pole residuals documented in source files. Error diagnostics are not bounds. For 1_4 compare alternate sector charts, high-order interpolation noise grows at large N.',z=.5,indices_count=118,powers=list(range(-4,1)),combined112=base.tolist(),six=ans,combined118=bare.tolist(),sum_abs_change=sum(np.abs(d['change'])for d in ans.values()).tolist(),alternate_14=read('dual_1_4')['runs'][-1])
if __name__=='__main__':
    a=join()
    print(a['combined118'],a['sum_abs_change'])
    (ROOT/'results/v8six_join.json').write_text(json.dumps(a,indent=2)+'\n')
