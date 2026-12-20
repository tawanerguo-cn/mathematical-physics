"""Composite three-photon cut. Separate the expensive interior and endpoint rules."""
from v20pure_faces import *
def face_totals(d):
    return np.array([np.sum(d['faces'][str(i)],axis=0)for i in range(12)])
def spectra(d):
    return np.array([d['rows'][str(i) if '0' in d['rows'] else i]for i in range(12)])
def interior(z,n,m,h,smooth=True,source=None):
    if source is not None:
        data=read(source)
        assert [data[k]for k in ('z','n','m','h')]==[z,n,m,h]
        assert data.get('smooth',False)==smooth and data['roots']
    else:
        data=evaluate(z,n,m,h,smooth=smooth,scale=0 if smooth else 1)
    A=poles(z,n,m,h,scale=0 if smooth else 1,smooth=smooth,tiny=data['tiny'],reduced=True,lattice=True)
    diff=spectra(data)-face_totals(A)
    return dict(grid=data,faces=A,interior=diff[:,-1].tolist(),leak=float(np.max(np.abs(diff[:,:-1]))))
def combine(z,P,F,gg=None,GF=None):
    g=face_totals(F).copy()
    g[:,4]+=P['interior']
    if gg is None:gg=read('v20puregg'+(''if z==.5 else'_'+str(z)))['values']
    if GF is None:GF=read('v20purefour')['points'][str(z)]['estimates'][-1]['series']
    R={'PP':g[:6].sum(0).tolist(),'PG_low':g[6:10].sum(0).tolist(),
       'PG_high':g[10:].sum(0).tolist(),'GG':[0,*gg]}
    d=merge(z,GF,R)
    err=d['H5_no_exchange']
    d['crosscheck']={str(l):float(sum(err[-k-1]*l**k/factorial(k)for k in range(5)))for l in [0,3,6,9,12]}
    return d
def export(data,name):
    path=ROOT/'results'/(name+'.json')
    path.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
def execute(z,label,n,m,h):
    s=label[0]
    sm=s=='s'
    if s=='f':
        out=poles(z,n,m,h,scale=0,smooth=True,reduced=True)
        print(z,label,'endpoints',round(out['seconds'],1),face_totals(out).sum(0),flush=True)
    else:
        src=None
        if z==.5:src=f'v20pure_tensor_{"s"if sm else""}{n}_{m}_{h}'
        out=interior(z,n,m,h,sm,src)
        print(z,label,'interior',sum(out['interior']),'pole leak',out['leak'],flush=True)
    export(out,f'v20pure_comp_{z}_{label}')
if __name__=='__main__':
    import sys
    for s in sys.argv[1:]:
        z,label,ns=s.split(':')
        execute(float(z),label,*map(int,ns.split(',')))
