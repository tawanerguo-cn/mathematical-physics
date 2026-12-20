"""Verify possible LP support from lower-dimensional terms multiplied by explicit b."""
from v20backrv_next import *
def verify():
    a=json.loads(filename('orphan.json').read_text(encoding='utf8'))
    S=degrees('RV')
    total=Counter();other=[]
    for x in a['examples']:
        i=x['i'];V=np.array(directions('RV')[i][-1]);s=np.array(S[i][1])
        h=pack(x,V,s)
        if h is None:h=[None,[evaluate(x,seed,lower=1)for seed in (101,211)]]
        total[x['d']]+=1
        for r in h[1]:
            assert r is not None
            if r:other.append((i,x['d'],x['r'],r))
    print(a['need'],total,'other',len(other),other[:6])
    assert not other
if __name__=='__main__':guard(810);verify()
