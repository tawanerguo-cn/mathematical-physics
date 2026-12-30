"""The GG pole assembly on new angles reuses the prior three-point recipe."""
from v20mixnine import *
def regression(z):
    g=dict(GA=read(f'v20mixfour_{z}_24')['parts'],GFasym=read(f'v20mixasym_{z}_26')['parts'])
    p=read('v20purefour')['points'][str(z)]['estimates'][-1]
    GF=array(p['parts'] if 'parts'in p else p['pairs'])
    pol,res,soft=closed(z,g,GF)
    old=read('v20mixgg')['points'][str(z)]['mean'][:3]
    diff=pol-old
    assert abs(diff).max()<1e-6
    return dict(poles=pol.tolist(),differences=diff.tolist(),consistency=res.tolist())
if __name__=='__main__':
    result={str(z):regression(z)for z in (.25,.5,.75)}
    save(ROOT/'results/v20mixnine_grid_check.json',result)
    print(result)
