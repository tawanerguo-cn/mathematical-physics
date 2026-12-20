"""Direct transverse reassembly of all 18 corrected E-color entries."""
from v20jreik_i2_run import *

def test_all():
    low=load('v20jreik_i2.json')
    low.update(load('v20jreik_i2_q.json'))
    low.update(load('v20jreik_i2_dbl.json'))
    high=load('v20jreik_i2_gram.json')
    seed=load('v20jpent_auditi2.json')
    for E in LIST:
        h=tag(E)
        high[h]={c:{d:{k:q*s.sympify(v)for k,v in y.items()}
                    for d,y in seed[h].items()}for c,q in ratios(E).items()}
    def read(v,k):
        return sum(s.sympify(z[str(k)])for z in v.values())
    report={}
    for h,terms in sorted(low.items()):
        for c,T in terms.items():
            key=c+'_'+h
            old=load('v20jpent_'+key+'_cut2all.json')
            fixed=load('v20jpent_'+key+'_cut2fixed.json')
            new={k:s.expand(read(T,k)+read(high[h][c],k))for k in range(-6,2)}
            assert all(not s.expand(new[k]-s.sympify(fixed[str(k)]))for k in new),key
            report[key]={ 'new':new,'delta':{k:s.expand(new[k]-s.sympify(old[str(k)]))for k in new} }
    assert len(report)==18
    return report

if __name__=='__main__':
    data=test_all()
    write('v20jreik_i2_fixed.json',data)
    print('18 corrected pinch-2 entries agree at all 8 orders with direct transverse integration.')

