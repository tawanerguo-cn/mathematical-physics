"""Exact volume and minimal-support audit for all joint high-rank RV subdivisions."""
import v20vvbulk_check as check
from v20vvbulk_fan import tight
from v20vvbulk_cube import *
def verified(dim,supp):
    fans=tight(dim,supp)
    assert sum(Q(det,prod(sum(r)for r in T))for T,det in fans)==1
    for T,det in fans:
        for S in supp:
            powers=np.array(S)@np.array(T).T
            assert np.any(np.all(powers==powers.min(0),axis=1))
    return fans
def audit():
    fan=cache(verified)
    t=time.time();rows=[]
    for k,ids,data in check.supports():
        result=check.compare(k,data,k in (family[1],family[3]),fan)
        result['all_charts_volume_one']=True
        result['raw_rows']=len(ids)
        groups=list(map(__import__('ast').literal_eval,result['low_groups']))
        print(k,result['cone_count'],result['max_slope'],result['max_ray_entry'],max(map(len,groups)),
              min(min(x)for x in groups if x),time.time()-t,flush=True)
        rows.append(result)
    (root/'results/v20vvbulk_fan.json').write_text(json.dumps(rows)+'\n',encoding='utf-8')
if __name__=='__main__':audit()
