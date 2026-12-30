"""Anisotropic refinement driven by one-direction moment discrepancies."""
from v20ab_psregular import *
def solve(alt=False):
    if alt:return cross()
    t0=time.time()
    reg=json.loads((ROOT/'results/v20ab_psregular_18_scaled.json').read_text(encoding='utf-8'))
    prior=json.loads((ROOT/'results/v20ab_pssum_18m.json').read_text(encoding='utf-8'))['charts']
    rows=[]
    for a in reg['charts']:
        j=a['i']
        d=np.abs(a['tail'])
        diff=abs(a['value']-prior[j]['series'][-1])
        if max(d)<3e-8 and diff<3e-9:continue
        e=atlas()[j]
        # Scale each direction from the size of its last four integrated modes.
        n=[int(np.clip(np.ceil(21+2.1*np.log10(max(v,1e-14)/1e-8)),15,30)) for v in d]
        if max(n)<23:n[int(np.argmax(d))]=23
        sc=[1.25+.125*(sum(m)-1) for m in e['M']]
        if alt:
            n=[k+2 if k>=22 else k+1 for k in n]
            sc=[a*1.12 for a in sc]
        li=(6,2) if alt else (5,1)
        v,err=regular(e,n,sc,1,li)
        rows.append(dict(i=j,n=n,scale=sc,lift=li,value=v,tail=err))
    return dict(alt=alt,seconds=time.time()-t0,charts=rows)

def cross():
    prior=json.loads((ROOT/'results/v20ab_psadapt_main.json').read_text(encoding='utf-8'))
    t0=time.time();rows=[]
    for a in prior['charts']:
        j=a['i'];e=atlas()[j]
        err=np.abs(a['tail'])
        if max(err)<2e-9:continue
        n=[v+(9 if w>2e-9 else 4 if w>5e-10 else 0) for v,w in zip(a['n'],err)]
        sc=[1.73 if w>2e-9 else 1.18+.16*(sum(axis)-1) for w,axis in zip(err,e['M'])]
        v,d=regular(e,n,sc,1,(4,1))
        rows.append(dict(i=j,n=n,scale=sc,lift=(4,1),value=v,tail=d))
    return dict(alt=True,seconds=time.time()-t0,charts=rows)
if __name__=='__main__':
    for s in sys.argv[1:]:
        if s not in ('main','alt'):continue
        data=solve(s=='alt')
        path=ROOT/f'results/v20ab_psadapt_{s}.json'
        path.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
        print(s,len(data['charts']),data['seconds'],flush=True)
