"""Combine the mixed GG projections with an independently fixed control variate."""
from v20mixgg import np,ROOT,json,soft_base
from v20mixgg_poles import prod
C=18.
PROD={.25:(245031,443),.5:(542671,443),.75:(905134,443)}
ANGULAR={.25:(140912,3003),.5:(79401,3003),.75:(570021,4027)}
PILOT={.25:(17,83147,443),.5:(19,273690,187),.75:(17,95237,443)}
def get(name):return json.loads((ROOT/'results'/name).read_text(encoding='utf8'))
def stats(a):
    return {'mean':np.mean(a,axis=0).tolist(),'stderr':(np.std(a,axis=0,ddof=1)/len(a)**.5).tolist()}
def sample(z,poles,tag):
    m,seed,mode=tag
    name=f'v20mixgg_{z}_{m}_{seed}_{mode}.json'
    a=get(name)
    assert len(a['runs'])>=8
    e=np.array([r['raw']for r in a['runs']])
    g=e[:,:4].sum(1)
    s,h=soft_base(z)
    p=np.tile(s,(len(g),1));p[:,3]+=e[:,4,3]
    both=g+p
    control=both[:,3]+C*(both[:,2]-poles[2])
    return dict(source=name,scrambles=len(g),direct=stats(both),controlled=stats(control),
                samples=[dict(seed=row['seed'],nodes=1<<m,direct=v.tolist(),controlled=float(cv),shift=float(cv-v[3]))
                         for row,v,cv in zip(a['runs'],both,control)],
                gamma_direct=stats(g),gamma_controlled=stats(control-p[:,3]),ij=stats(p),
                soft=dict(**stats(e[:,4,:3]),expected=h.tolist()))
def summarize(z):
    data=get('v20mixgg_poles.json')[str(z)]
    poles=data['closed_poles']+[data['total'][2]]
    pilot=sample(z,poles,PILOT[z])
    new=sample(z,poles,(18,*PROD[z]))
    angular=sample(z,poles,(17,*ANGULAR[z]))
    val=np.array(poles+[(new['controlled']['mean']+angular['controlled']['mean'])/2])
    err=[None,None,None,float(np.hypot(new['controlled']['stderr'],angular['controlled']['stderr'])/2)]
    direct=(np.array(new['direct']['mean'])+angular['direct']['mean'])/2
    direct_err=np.hypot(new['direct']['stderr'],angular['direct']['stderr'])/2
    s0=soft_base(z)[0]
    ij=s0.copy();ij[3]=(new['ij']['mean'][3]+angular['ij']['mean'][3])/2
    # Keep errors from the four-body quadrature distinct from sampling errors.
    gold=get(data['GF_asym'])['GG']
    old=get(f'v20mixasym_{z}_20.json')['GG']
    dg=2*prod(data['C'],np.array(gold[1:])-old[1:])[:3]
    return dict(z=z,mean=val.tolist(),stderr=err,gamma_i=(val-ij).tolist(),ij=ij.tolist(),
                combined_direct=dict(mean=direct.tolist(),stderr=direct_err.tolist()),
                control_shift=float(val[3]-direct[3]),
                raw_poles=data['total'],fourbody_asym=data['GF_asym'],asym_difference_from_n20=dg.tolist(),
                production=new,angular=angular,comparison=pilot)
if __name__=='__main__':
    tab=dict(powers=[-3,-2,-1,0],control=C,
             description='FFA GG only. gamma_i includes both colored-leg choices. The first three entries are projected poles. The finite part uses the equal mean of two independent maps with a fixed single-pole control variate. The comparison samples are separate. Standard errors cover independent scrambles only.',
             points={})
    for z in PROD:
        r=summarize(z)
        tab['points'][str(z)]=r
        print(z,r['mean'],r['stderr'],r['comparison']['controlled'],flush=True)
    (ROOT/'results/v20mixgg.json').write_text(json.dumps(tab,indent=1,allow_nan=False)+'\n',encoding='utf8')
