"""Check the corrected fixed-angle wrapper and preserve the bare archive."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
from v20ninepure_exchange import WORK,ROOT,setup,ide,ib,quadruple,guarded,get,put,np,NINE,ANGLES
import v20cmex as cm
import v20cmex_shift as cs
import shutil
def check():
    setup()
    target=WORK/'cmex'
    target.mkdir(parents=True,exist_ok=True)
    for file in cm.WORK.glob('v20cmex[012].*'):
        if not (target/file.name).exists():
            shutil.copyfile(file,target/file.name)
    if not (target/'v20ident_data.hpp').exists():
        shutil.copyfile(ib.area/'v20ident_data.hpp',target/'v20ident_data.hpp')
    cm.WORK=cs.WORK=target
    x=np.random.default_rng(79052).uniform(.13,.87,(19,8))
    y,w=ide.chart(x)
    data={}
    def diff(a,b):return float(np.max(abs(a-b)/(1+abs(b))))
    for z in NINE:
        q=quadruple(x,z,140)
        g=guarded(x,z,140,[])
        bare=quadruple(x,z,140,corrected=False)
        legacy=guarded(x,z,140,[],corrected=False)
        ref=ide.local(x,z,140,wide=True)
        old=ib.evaluate_legacy(y,z,True,140)
        rold=ide.colours(w*(old[:,0]-old[:,2]-old[:,4]),w*(old[:,1]-old[:,3])).T
        shift=cs.colours(cs.shift(y,z,140,p=2))*w[:,None]
        t=dict(corrected=diff(q,ref),bare=diff(bare,rold),guard=diff(g,ref),guard_bare=diff(legacy,rold),
               addition=diff(q,bare+shift))
        assert max(t.values())<2.e-6,(z,t)
        if z in ANGLES:
            entry=get('v20ninepure_quad_check.json')[str(z)][-1]['nonfinite_nodes']
            nodes=np.array([a['node']for a in entry])
            assert np.isfinite(quadruple(nodes,z,140)).all()
            t.update(recovered=len(nodes))
        print(z,t)
        data[str(z)]=t
    return data
if __name__=='__main__':put('v20ninepure_shift_check.json',check())
