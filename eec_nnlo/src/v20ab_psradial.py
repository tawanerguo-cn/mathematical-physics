"""A second PS radial map and refinement of its ratio directions."""
from v20ab_pssum import *
def embedded():
    t0=time.time()
    rows=[]
    for j in range(40):
        e=atlas()[j]
        n=[(23 if sum(r)>1 else 17) for r in e['M']]
        sc=[1.32+.03*(sum(r)-1) for r in e['M']]
        a,q=chart(e,n,sc,lift=None,embedded=4)
        rows.append(dict(i=j,n=n,scale=sc,series=a.tolist(),tail=q.tolist()))
    return dict(charts=rows,seconds=time.time()-t0)

def refine():
    src=json.loads((ROOT/'results/v20ab_psradial_embed.json').read_text(encoding='utf-8'))
    t0=time.time()
    rows=[]
    for v in src['charts']:
        j=v['i'];e=atlas()[j]
        d=np.max(np.abs(v['tail']),axis=1)
        if max(d)<1.5e-8:continue
        n=[int(max(z-2,min(29,z+3+np.ceil(1.6*np.log10(max(a,1e-14)/1e-8))))) for z,a in zip(v['n'],d)]
        sc=[1.82 if sum(r)==1 and (r[0] or r[1]) else 1.25 for r in e['M']]
        a,q=chart(e,n,sc,lift=None,embedded=4)
        rows.append(dict(i=j,n=n,scale=sc,series=a.tolist(),tail=q.tolist()))
    return dict(charts=rows,seconds=time.time()-t0)

if __name__=='__main__':
    for x in sys.argv[1:]:
        if x=='base':
            run(20,scale=1.25,lift=None,indices=range(40),path=ROOT/'results/v20ab_psradial_20.json')
        elif x in ['embed','refine']:
            out=embedded() if x=='embed' else refine()
            print(x,len(out['charts']),out['seconds'])
            (ROOT/f'results/v20ab_psradial_{x}.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
