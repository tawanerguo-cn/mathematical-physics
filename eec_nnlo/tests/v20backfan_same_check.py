"""Check the archived projections and the independent rapidity residue, without fitting."""
from v20rfseven_guard import install
install(875)
from v20backfan_samereport import *
import gzip
def run():
    a=read('backfan_samebeta_4_5_0_541')
    assert len(set(a['seeds']))==2 and not a['miss']and not a['diff']
    assert a['rows'][0]==a['rows'][1]
    v=read('backfan_samereport_4')
    same,checks=allsame(4)
    assert pack(same)==v['same']and checks==v['cross_dimension_checks']
    split=unpack(read('backfan_splitreport')['data'])
    combined=unpack(v['combined']);nr=0
    for k in (2,3):
        for c in colors:
            for p in range(-5,-4+1-int(k==2)):
                for t in range(-3,1):
                    z=k,c,p,t
                    assert s.expand(same[z]+split[z]-combined[z])==0
                    if t==-3:
                        assert s.expand(3*same[z]+split[z])==0
                        nr+=1
    assert nr==v['rapidity_cubic_checks']==21
    counts=[]
    for name,target in (('4_5',3773),('3_3',9254)):
        with gzip.open(results/f'v20backfan_samejet_{name}_0_541.jsonl.gz')as f:
            count=sum(1 for _ in f)
        assert count==target
        counts.append(count)
    print('Projection agreement, overlap coefficients, cubic identities, CRC-checked jet records:',a['seeds'],checks,nr,counts)
if __name__=='__main__':run()
