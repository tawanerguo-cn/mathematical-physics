"""The apparent b^-4 from three simultaneous phase rays and Gamma(-b) vanishes."""
from v20vvbulk_cube_build import *
def audit():
    k=(2,2);data=factor22(readcube(k))
    stats={}
    for col in (0,1):
        bounds=[]
        for all_degrees in (False,True):
            d={h:v for h,v in data.items()if h[0]==col and(all_degrees or v[0])}
            counts=Counter(int(sum(L<=0))for _,_,_,L,_ in chartrows(k,d))
            assert sum(counts.values())==2352
            bounds.append(dict(terms=len(d),by_pole_count=dict(sorted(counts.items()))))
        assert max(bounds[0]['by_pole_count'])<=2
        assert max(bounds[1]['by_pole_count'])<=3
        stats[labels[col]]=dict(constant_numerator=bounds[0],all_powers=bounds[1],first_possible_b_power=-3)
    return stats
if __name__=='__main__':
    info=audit()
    print(info)
    (root/'results/v20vvbulk_cube_poles.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf-8')
