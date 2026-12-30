"""Conservative backward residue disks from compressed Mellin supports."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20input import results,getlines
from fractions import Fraction
from collections import Counter
import json,gzip

def audit(cut):
    table=json.loads((results/f'v20cones_mellin_{cut}.json').read_text(encoding='utf8'))
    deg=json.loads(gzip.decompress((results/f'v20degrees_mellin_{cut}.json.gz').read_bytes()))
    witness=[];anc=Counter();width=0
    for i,((e,M,V),r,(L,S)) in enumerate(zip(getlines('M'+cut),table['rows'],deg,strict=True)):
        d=r[0];assert d==len(V[0])
        w=[v[1+int(cut=='RR')]for v in V]
        T=sum(sorted([max(0,-j)for j in w],reverse=True)[:d])
        ratio=max(Fraction(1),Fraction(r[-1])-1)
        witness.append((ratio**T,i,str(ratio),T))
        width=max(width,max(map(abs,w)))
        anc[sum(sorted((int(j>=0 and l<=0)for j,l in zip(w,L)),reverse=True)[:d])]+=1
    R,i,q,T=max(witness)
    print(cut,i,q,T,float(1/(1+R)),max(anc),flush=True)
    return dict(worst_family=i,cone_mass_ratio_minus_one=q,weight_bound=T,rho_inverse=str(R),
                y_radius=str(1/(1+R)),maximum_abs_w=width,positive_n0_upper=max(anc))

if __name__=='__main__':
    report={cut:audit(cut)for cut in ('UV','RR','RV')}
    (results/'v20backfan_radius.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
