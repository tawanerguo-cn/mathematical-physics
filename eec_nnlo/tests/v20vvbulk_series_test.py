"""Check all ray minima on the reduced table, exact cards, selected full summands."""
from v20vvbulk_series import *
import hashlib

def cardtest():
    tested=0
    for d in range(6):
        for a in ((0,2,12)if not d else (2,12)):
            for n in (0,3,7):
                for i in range(n+1):
                    out=[Q(0)]*9
                    for j in range(n-i+1):
                        c=(-1)**j*comb(n,i)*comb(n-i,j)
                        t=i+j+1-d
                        if t==0:
                            out[0]+=Q(c,a)
                        else:
                            for r in range(9-int(d>0)):
                                out[r+int(d>0)]+=Q(c*(-a)**r,t**(r+1))
                    assert Poly(out)==card(n,i,d,a,8)
                    tested+=1
    return tested
def run():
    report=dict(mellin_card_identities=cardtest(),cone_audit=[],samples=[])
    raw=readatlas()
    base=json.loads((root/'results/v20vvbulk_fan.json').read_text(encoding='utf-8'))
    for target,k in zip(base,family):
        t=time.time()
        data={key:v for key,v in raw.items()if key[0]==k}
        seen=Counter();mx=0;sample=None
        for chart in plans(k,data):
            desc,R,det,d,V=chart
            key=tuple(sorted(d))
            seen[key]+=1
            mx=max(mx,sum(d))
            if sample is None and desc[0]in (2,3,4)and max(d)>=3:sample=chart
        assert target['cone_count']==sum(seen.values())
        report['cone_audit'].append(dict(k=k,cones=sum(seen.values()),max_derivatives=mx,
            worst_pole_axes=max(sum(x>0 for x in h)for h in seen),
            groups={str(key):n for key,n in seen.items()}))
        desc,R,det,d,V=sample
        index=[q-1 if q else 1 for q in d]+[2]
        z=term(k,data,sample,Q(1,3),5,index)
        assert z['arg']>0 and any(z['P'].values())
        report['samples'].append(dict(k=k,plan=sample,t0='1/3',z='9/25',order=5,index=index,
            shift=z['shift'],arg=str(z['arg']),paired=z['paired'],
            coeffs={c:list(map(str,v.coeffs()))for c,v in z['P'].items()}))
        print(k,report['cone_audit'][-1]['cones'],mx,round(time.time()-t,2),flush=True)
    assert sum(x['cones']for x in report['cone_audit'])==69984
    (root/'results/v20vvbulk_series_test.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':run()
