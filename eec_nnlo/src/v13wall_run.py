from v13wall import *
def arr(x): return np.array(x,dtype=float).tolist()
def patch(z,lo,hi,h,n,m):
    x,g=gauss(h,0,1)
    out=0
    for t,G in zip(x,g):
        for s,H in zip(x,g):
            y=(1-t)/3+t*np.array([.5-.125*s,.25+.125*s,.25])
            w=1-y
            out=out+(G*H*t/16)*energy(z,w,lo,hi,n,m)
    print('patch',h,n,m,out,flush=True)
    return arr(out)
def save(doc):
    (root/'results/v13wall.json').write_text(json.dumps(doc,indent=1)+'\n')
def run():
    w=[.55,.68,.77]
    radii=[.04,.02,.01,.005]
    doc=dict(columns=cols,variable='u=-epsilon',orders=[-2,-1],radii=radii,samples=[],patch=dict(z=.95,T=[.5,.95],min_sij_over_S=.25,area=1/32,grids=[]))
    for z,v,ww,lo,hi in [(.95,.4,w,.36,.93),(.85,.63,w,.51,.81),(.9,.37,[.6,.6,.8],.44,.89),(.5,.53,w,.12,.49)]:
        p=z,v,ww,lo,hi
        wall=bywall(*p,24)
        cs=np.array([caps(*p,r,34,68) for r in radii])
        a=(4*cs[1:]-cs[:-1])/3
        check=(16*a[1:]-a[:-1])/15
        print(p,wall,check-wall[1],flush=True)
        item=dict(z=z,v=v,w=ww,T=[lo,hi],D=arr(sorted(set(angles(shape(ww)).values()))),wall=arr(wall),caps=arr(cs),extrapolated=arr(check))
        item['energy']=[dict(n=n,m=m,value=arr(energy(z,ww,lo,hi,n,m)))for n,m in [(16,14),(24,20),(34,28)]]
        doc['samples'].append(item)
        save(doc)
    for h,n,m in [(4,14,12),(6,18,16),(8,22,20),(10,26,22)]:
        doc['patch']['grids'].append(dict(h=h,n=n,m=m,value=patch(.95,.50,.95,h,n,m)))
        save(doc)
if __name__=='__main__':run()
