"""Cross-check the moment and all nine h=1 projections on independent spinor currents."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v6sing import np,zs,root,json,work,build,rr,weight4

def spin():
    import singlet_eik_tree as tree
    from singlet_eik_rr import draw
    from singlet_eik import recoiled,soft
    if not (work/'rr.so').is_file():build()
    v=np.random.default_rng(837601).uniform(.12,.88,(32,8))
    def f(z):
        y=np.log(z*(1-zs)/(zs*(1-z)))**2
        return np.r_[2*z*(1-z),np.exp(-y/2)*(15-10*y+y**2)/(8*np.sqrt(2*np.pi)*zs*(1-zs))]
    direct=[];four=[]
    for pt,j,x,n,w in map(draw,v):
        event=recoiled(pt,x,n)
        norm=j*w*x*(1-x)**2/64
        direct.append(norm*(tree.real(event)*tree.weight(event,f)-soft(event)*tree.Gs(pt)*tree.weight(pt,f)))
        four.append(tree.weight(pt,f))
    ref=np.array(direct)
    ref4=np.array(four)
    got=rr(v)[:,2:]
    got4=weight4(np.array([draw(t)[0] for t in v]),np.ones(len(v)),np.ones(len(v)))[:,2:]
    scale=lambda a,b:float(np.max(abs(a-b)/(1+abs(b))))
    data={'seed':837601,'sample':len(v),'scale':'max(abs(x-y)/(1+abs(y)))','trace_vs_spinor_5':scale(got,ref),'weight_4':scale(got4,ref4)}
    print(data)
    assert data['trace_vs_spinor_5']<2.e-8 and data['weight_4']<1.e-10
    if '--save' in sys.argv:(root/'results/v6sing_spinor.json').write_text(json.dumps(data,indent=2)+'\n')
def regression():
    from v6sing_box import replay
    from v6sing_collect import read
    r,=[row for row in read('box_replay') if row['seed']==68828 and row['index']==3821]
    v=np.array(r['v'])
    val=replay(v,52)
    np.testing.assert_allclose(val,r['after'],rtol=3e-12,atol=1e-20)
    assert abs(val[1])<1e-5 and abs(r['before'][1])>50
    print('boxed gluon-pair regression',r['before'][1],val[1])
if __name__=='__main__':
    spin()
    regression()
