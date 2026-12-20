"""Quick regression for the finite B integrand. Use --full for the pressure paths."""
from v20bulk import *
from v20bulk_blocks import midpoint,block
from v20bulk_check import controls,check
import sys,json

def run():
    data=json.loads((root/'results/v20bulk.json').read_text(encoding='utf-8'))
    assert len(data['runs'])==6
    for rec in data['runs']:
        np.testing.assert_allclose(np.array(rec['colors'])@weights,rec['bulk'],atol=1.e-8)
    c=data['summary']['bulk']
    assert c['low'][0]>0 and c['low'][3]<0<c['high'][3]
    controls()
    for j in range(3):
        x=[1,.83,.58,.44,.27,.16,.04,.83,1.74]
        a=sample(j,x,2,False,1)[0]
        b=(projected(j,x,-1,2,2)[0]+projected(j,x,-1,2,3)[0])/2
        np.testing.assert_allclose(a,b,rtol=1.e-9,atol=1.e-11)
        xyz,w=block(midpoint(0,[0]),j,0,False,False,False)
        assert w[0]>0 and np.isfinite(sample(j,xyz,beta=True)).all()
        z=projected(j,x,.5,2,2)
        assert np.linalg.norm(z)>0
    if '--full' in sys.argv:check()
    print('4D bulk and detector roots OK')

if __name__=='__main__':run()
