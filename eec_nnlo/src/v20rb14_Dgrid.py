"""Two independent contiguous directions at one pre-expansion point."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(980)
from v20rb14_Dlow import *
from v20ledger import points
def compare(code='335_0'):
    data=[]
    configs=[('fast',380,888),('low3',420,968)]
    for mode,n,steps in configs:
        ctx.prec=450
        h=C('1.043')
        row=at_point(h,code,n,points,'1e-16',mode=mode,steps=steps)
        out={f'{c}/{z}':v.mid()for (i,c),q in row.items()for z,v in q.items()}
        print(mode,[(z,v.str(13))for z,v in out.items()],flush=True)
        assert all(v.is_finite()for v in out.values())
        data.append(out)
    a,b=data
    delta={z:float(abs(a[z]-v)/(1+abs(v)))for z,v in b.items()}
    print('grid errors',delta,flush=True)
    doc=dict(scope='Single source subgroup and b=0.043 only. Interior Dz and C-parameter before Laurent extraction.',
             code=code,configs=configs,
             scaled=delta,values=[{z:v.real.mid().str(35,radius=False)for z,v in row.items()}for row in data])
    assert max(delta.values())<1e-10
    (root/f'results/v20rb14_grid_{code}.json').write_text(json.dumps(doc,indent=1)+'\n',encoding='utf8')
    return delta
if __name__=='__main__':compare(sys.argv[1])

